"""Self-contained visual quality-control reports for fMRI preprocessing."""

from __future__ import annotations

import html
import json
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np

from ..bids_resolver import BidsResolver
from .metrics import (
    FD_REFERENCE_MM,
    TemporalQC,
    _nifti_info,
    compute_framewise_displacement,
    compute_temporal_metrics,
)


@dataclass
class Reportlet:
    section: str
    title: str
    description: str
    path: Optional[Path] = None
    alternate_path: Optional[Path] = None
    warning: Optional[str] = None
    inputs: Tuple[Path, ...] = ()


def _write_json(path: Path, payload: object) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)
    return path


def _canonical_volume(path: Path, volume: Optional[int] = None) -> np.ndarray:
    image = nib.as_closest_canonical(nib.load(str(path)))
    if len(image.shape) == 4:
        index = image.shape[3] // 2 if volume is None else int(volume)
        index = max(0, min(index, image.shape[3] - 1))
        data = np.asarray(image.dataobj[..., index], dtype=np.float32)
    elif len(image.shape) == 3:
        data = np.asarray(image.dataobj, dtype=np.float32)
    else:
        raise ValueError(f"expected a 3D or 4D NIfTI image: {path}")
    if np.isfinite(data).all():
        return data
    return np.nan_to_num(data, copy=True)


def _canonical_pair(
    first: Path, second: Path, volume: Optional[int] = None
) -> Tuple[np.ndarray, np.ndarray]:
    left = _canonical_volume(first, volume)
    right = _canonical_volume(second, volume)
    if left.shape != right.shape:
        raise ValueError(
            f"image grids differ: {first.name} {left.shape} versus "
            f"{second.name} {right.shape}"
        )
    return left, right


def _positive_limits(data: np.ndarray) -> Tuple[float, float]:
    finite = data[np.isfinite(data)]
    positive = finite[finite > 0]
    values = positive if positive.size else finite
    if not values.size:
        return 0.0, 1.0
    low, high = np.percentile(values, [1.0, 99.0])
    if not np.isfinite(high) or high <= low:
        high = low + 1.0
    return float(low), float(high)


def _center_indices(data: np.ndarray) -> Tuple[int, int, int]:
    finite = np.isfinite(data)
    positive = finite & (data > 0)
    coordinates = np.argwhere(positive)
    if not coordinates.size:
        return tuple(int(size // 2) for size in data.shape)  # type: ignore[return-value]
    lower = coordinates.min(axis=0)
    upper = coordinates.max(axis=0)
    return tuple(int(value) for value in ((lower + upper) // 2))  # type: ignore[return-value]


def _slice(data: np.ndarray, axis: int, index: int) -> np.ndarray:
    if axis == 0:
        plane = data[index, :, :]
    elif axis == 1:
        plane = data[:, index, :]
    else:
        plane = data[:, :, index]
    return np.rot90(plane)


def _draw_triptych(
    axes: Sequence[plt.Axes],
    data: np.ndarray,
    *,
    cmap: str = "gray",
    limits: Optional[Tuple[float, float]] = None,
    indices: Optional[Tuple[int, int, int]] = None,
) -> None:
    indices = indices or _center_indices(data)
    limits = limits or _positive_limits(data)
    labels = ("Sagittal", "Coronal", "Axial")
    for axis, image_axis, index, label in zip(
        axes, (0, 1, 2), indices, labels
    ):
        axis.imshow(
            _slice(data, image_axis, index),
            cmap=cmap,
            vmin=limits[0],
            vmax=limits[1],
            interpolation="nearest",
        )
        axis.set_title(label, fontsize=9)
        axis.set_axis_off()


def _save_figure(
    figure: plt.Figure, path: Path, *, png: bool = True
) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(
        path,
        format="svg",
        bbox_inches="tight",
        facecolor="white",
        metadata={"Date": None},
    )
    if png:
        # Rasterized twin for visual QC agents (VLMs cannot read SVG).
        png_path = path.with_suffix(".png")
        try:
            figure.savefig(
                png_path,
                format="png",
                dpi=150,
                bbox_inches="tight",
                facecolor="white",
            )
        except Exception:  # pragma: no cover - PNG is best-effort
            png_path.unlink(missing_ok=True)
    plt.close(figure)
    return path


def _plot_image_rows(
    rows: Sequence[Tuple[str, np.ndarray, str]],
    path: Path,
    *,
    shared_limits: bool = False,
) -> Path:
    figure, axes = plt.subplots(
        len(rows),
        3,
        figsize=(10.8, max(2.6, 2.45 * len(rows))),
        squeeze=False,
        constrained_layout=True,
    )
    limits = None
    if shared_limits:
        pooled = np.concatenate([row[1].ravel() for row in rows])
        limits = _positive_limits(pooled)
    reference_indices = _center_indices(rows[0][1])
    for row_axes, (label, data, cmap) in zip(axes, rows):
        _draw_triptych(
            row_axes,
            data,
            cmap=cmap,
            limits=limits,
            indices=reference_indices if data.shape == rows[0][1].shape else None,
        )
        row_axes[0].text(
            -0.04,
            0.5,
            label,
            transform=row_axes[0].transAxes,
            ha="right",
            va="center",
            rotation=90,
            fontsize=10,
            fontweight="bold",
        )
    return _save_figure(figure, path)


def _plot_contours(
    background: np.ndarray,
    overlays: Sequence[Tuple[str, np.ndarray, str]],
    path: Path,
) -> Path:
    for label, overlay, _ in overlays:
        if overlay.shape != background.shape:
            raise ValueError(
                f"{label} grid {overlay.shape} does not match background "
                f"{background.shape}"
            )
    figure, axes = plt.subplots(
        1,
        3,
        figsize=(10.8, 3.4),
        constrained_layout=True,
    )
    limits = _positive_limits(background)
    indices = _center_indices(background)
    for axis, image_axis, index, label in zip(
        axes, (0, 1, 2), indices, ("Sagittal", "Coronal", "Axial")
    ):
        axis.imshow(
            _slice(background, image_axis, index),
            cmap="gray",
            vmin=limits[0],
            vmax=limits[1],
            interpolation="nearest",
        )
        for overlay_label, overlay, color in overlays:
            plane = _slice(overlay, image_axis, index)
            if np.nanmax(plane) > 0:
                axis.contour(
                    plane,
                    levels=[0.5],
                    colors=[color],
                    linewidths=0.8,
                )
        axis.set_title(label, fontsize=9)
        axis.set_axis_off()
    legend = [
        plt.Line2D([0], [0], color=color, lw=2, label=label)
        for label, _, color in overlays
    ]
    figure.legend(handles=legend, loc="lower center", ncol=max(1, len(legend)))
    return _save_figure(figure, path)


def _plot_fieldmap(
    magnitude: np.ndarray, fieldmap: np.ndarray, path: Path
) -> Path:
    if magnitude.shape != fieldmap.shape:
        raise ValueError(
            f"magnitude grid {magnitude.shape} does not match fieldmap "
            f"{fieldmap.shape}"
        )
    figure, axes = plt.subplots(
        1,
        3,
        figsize=(10.8, 3.4),
        constrained_layout=True,
    )
    indices = _center_indices(magnitude)
    magnitude_limits = _positive_limits(magnitude)
    finite_fieldmap = fieldmap[np.isfinite(fieldmap) & (magnitude > 0)]
    vmax = (
        float(np.percentile(np.abs(finite_fieldmap), 98))
        if finite_fieldmap.size
        else 1.0
    )
    vmax = max(vmax, np.finfo(np.float32).eps)
    image = None
    for axis, image_axis, index, label in zip(
        axes, (0, 1, 2), indices, ("Sagittal", "Coronal", "Axial")
    ):
        axis.imshow(
            _slice(magnitude, image_axis, index),
            cmap="gray",
            vmin=magnitude_limits[0],
            vmax=magnitude_limits[1],
            interpolation="nearest",
        )
        overlay = np.ma.masked_where(
            _slice(magnitude, image_axis, index) <= 0,
            _slice(fieldmap, image_axis, index),
        )
        image = axis.imshow(
            overlay,
            cmap="coolwarm",
            vmin=-vmax,
            vmax=vmax,
            alpha=0.68,
            interpolation="nearest",
        )
        axis.set_title(label, fontsize=9)
        axis.set_axis_off()
    if image is not None:
        figure.colorbar(
            image,
            ax=list(axes),
            shrink=0.72,
            label="Fieldmap (rad/s)",
        )
    return _save_figure(figure, path)


def _plot_registration(
    t1: np.ndarray,
    before: np.ndarray,
    after: np.ndarray,
    path: Path,
) -> Path:
    for label, image in (("before SDC", before), ("after SDC", after)):
        if image.shape != t1.shape:
            raise ValueError(
                f"{label} grid {image.shape} does not match T1 grid {t1.shape}"
            )
    figure, axes = plt.subplots(
        2,
        3,
        figsize=(10.8, 6.2),
        squeeze=False,
        constrained_layout=True,
    )
    indices = _center_indices(t1)
    t1_limits = _positive_limits(t1)
    rows = (
        ("Before SDC", before, "#D55E00"),
        ("After SDC / EPI-to-T1", after, "#00A087"),
    )
    for row_axes, (row_label, epi, color) in zip(axes, rows):
        epi_values = epi[np.isfinite(epi) & (epi > 0)]
        epi_scale = (
            float(np.percentile(epi_values, 98)) if epi_values.size else 1.0
        )
        epi_scale = max(epi_scale, np.finfo(np.float32).eps)
        normalized = np.clip(epi / epi_scale, 0, 1)
        for axis, image_axis, index, label in zip(
            row_axes, (0, 1, 2), indices, ("Sagittal", "Coronal", "Axial")
        ):
            axis.imshow(
                _slice(t1, image_axis, index),
                cmap="gray",
                vmin=t1_limits[0],
                vmax=t1_limits[1],
                interpolation="nearest",
            )
            plane = _slice(normalized, image_axis, index)
            if np.nanmax(plane) > 0.2:
                axis.contour(
                    plane,
                    levels=[0.2, 0.5],
                    colors=[color],
                    linewidths=(0.9, 0.55),
                )
            axis.set_title(label, fontsize=9)
            axis.set_axis_off()
        row_axes[0].text(
            -0.04,
            0.5,
            row_label,
            transform=row_axes[0].transAxes,
            ha="right",
            va="center",
            rotation=90,
            fontsize=10,
            fontweight="bold",
            color=color,
        )
    return _save_figure(figure, path)


def _cut_indices(mask: np.ndarray, cuts: int = 7) -> Dict[int, List[int]]:
    """Choose evenly spaced cuts inside the nonzero bounding box."""

    if mask.ndim != 3:
        raise ValueError(f"cut mask must be 3D, got shape {mask.shape}")
    foreground = np.isfinite(mask) & (mask > 0)
    indices: Dict[int, List[int]] = {}
    for image_axis in range(3):
        collapsed = np.count_nonzero(
            foreground,
            axis=tuple(axis for axis in range(3) if axis != image_axis),
        )
        occupied = np.flatnonzero(collapsed)
        lower = int(occupied[0]) if occupied.size else 0
        upper = int(occupied[-1]) if occupied.size else mask.shape[image_axis] - 1
        indices[image_axis] = [
            int(value)
            for value in np.rint(
                np.linspace(lower, upper, num=cuts + 2)[1:-1]
            )
        ]
    return indices


def _plot_registration_mosaic(
    background: np.ndarray,
    path: Path,
    *,
    cuts: Mapping[int, Sequence[int]],
    contours: Sequence[Tuple[str, np.ndarray, str]] = (),
) -> Path:
    """Render the NiReports-style 7-cut mosaic used for image flicker."""

    for label, contour, _ in contours:
        if contour.shape != background.shape:
            raise ValueError(
                f"{label} grid {contour.shape} does not match background "
                f"{background.shape}"
            )
    figure, axes = plt.subplots(
        3,
        7,
        figsize=(14, 6.3),
        squeeze=False,
        constrained_layout=True,
    )
    limits = _positive_limits(background)
    for row, (image_axis, orientation) in enumerate(
        ((2, "Axial"), (0, "Sagittal"), (1, "Coronal"))
    ):
        for column, index in enumerate(cuts[image_axis]):
            axis = axes[row, column]
            axis.imshow(
                _slice(background, image_axis, int(index)),
                cmap="gray",
                vmin=limits[0],
                vmax=limits[1],
                interpolation="nearest",
            )
            for _, contour, color in contours:
                plane = _slice(contour, image_axis, int(index))
                if np.nanmax(plane) > 0:
                    axis.contour(
                        plane,
                        levels=[0.5],
                        colors=[color],
                        linewidths=0.5,
                    )
            if column == 0:
                axis.text(
                    -0.04,
                    0.5,
                    orientation,
                    transform=axis.transAxes,
                    ha="right",
                    va="center",
                    fontsize=9,
                )
            axis.set_axis_off()
    if contours:
        figure.legend(
            handles=[
                plt.Line2D([0], [0], color=color, lw=1.5, label=label)
                for label, _, color in contours
            ],
            loc="lower center",
            ncol=len(contours),
            frameon=False,
        )
    return _save_figure(figure, path)



def _plot_registration_paired(
    fixed: np.ndarray,
    moving: np.ndarray,
    white_matter: np.ndarray,
    path: Path,
    *,
    moving_limits: Optional[Tuple[float, float]] = None,
) -> Path:
    """Focused matched slices for visual judging; full mosaics remain available.

    Cuts depend only on the fixed anatomy, never on a model answer or defect.
    Both rows use the same fixed WM contour and voxel coordinates. The optional
    display limits keep controlled perturbation experiments paired in contrast.
    """
    if fixed.shape != moving.shape or fixed.shape != white_matter.shape:
        raise ValueError("paired registration images must share a grid")
    cuts = _cut_indices(fixed)
    views = ((2, "Axial", 4), (1, "Coronal", 3), (0, "Sagittal", 3))
    limits = (_positive_limits(fixed),
              moving_limits if moving_limits is not None else _positive_limits(moving))
    figure, axes = plt.subplots(2, 3, figsize=(10, 7), layout="constrained")
    for row, volume in enumerate((fixed, moving)):
        for column, (image_axis, label, cut) in enumerate(views):
            axis = axes[row, column]
            index = cuts[image_axis][cut]
            axis.imshow(_slice(volume, image_axis, index), cmap="gray",
                        vmin=limits[row][0], vmax=limits[row][1], interpolation="nearest")
            plane = _slice(white_matter > 0.5, image_axis, index)
            if np.any(plane):
                axis.contour(plane, levels=[0.5], colors=["#0000ff"], linewidths=0.5)
            axis.set_title(("T1 fixed" if row == 0 else "BOLD moving") + " / " + label)
            axis.set_axis_off()
    # Match the evaluated 150-dpi PNG exactly; report SVG is a separate view.
    path.parent.mkdir(parents=True, exist_ok=True)
    try:
        # Save the judge input first: constrained_layout may adjust axes on
        # successive draws, so exporting SVG must not alter the evaluated PNG.
        png_path = path if path.suffix.lower() == ".png" else path.with_suffix(".png")
        figure.savefig(png_path, dpi=150)
        if path.suffix.lower() != ".png":
            figure.savefig(path, dpi=150, metadata={"Date": None})
    finally:
        plt.close(figure)
    return path



def _plot_registration_geometry(
    fixed: np.ndarray, moving: np.ndarray, white_matter: np.ndarray,
    geometry: Any, path: Path, *, region_index: int = 0,
) -> Path:
    """Render a bounded, deterministic region with both local and global context.

    Only regions returned by the geometry check may be selected. Red points
    indicate absent signal support, not a confirmed registration failure.
    """
    if region_index < 0 or region_index >= max(1, len(geometry.regions)):
        raise ValueError("geometry region index is out of range")
    if geometry.regions:
        region = geometry.regions[region_index]
        lower, upper = (np.asarray(v) for v in region["bounds_voxel"])
        center = region["center_voxel"]
    else:
        lower, upper = np.zeros(3, dtype=int), np.asarray(fixed.shape)
        center = (np.asarray(fixed.shape) // 2).tolist()
    bounds = tuple(slice(int(lo), int(hi)) for lo, hi in zip(lower, upper))
    step = geometry.metrics["settings"]["sample_step"]
    # Restore sampled markers for visualization only; metrics use the original
    # decimated grid and never this nearest-neighbour display expansion.
    missing = geometry.unsupported_wm
    for axis in range(3):
        missing = np.repeat(missing, step, axis=axis)
    missing = missing[tuple(slice(0, n) for n in fixed.shape)]
    limits = (_positive_limits(fixed), _positive_limits(moving))
    figure, axes = plt.subplots(3, 3, figsize=(10, 10), layout="constrained")
    from matplotlib.patches import Rectangle
    for column, (image_axis, name) in enumerate(((2, "Axial"), (1, "Coronal"), (0, "Sagittal"))):
        index = int(center[image_axis])
        local_index = index - int(lower[image_axis])
        for row, volume in enumerate((fixed, moving)):
            ax = axes[row, column]
            ax.imshow(_slice(volume[bounds], image_axis, local_index), cmap="gray",
                      vmin=limits[row][0], vmax=limits[row][1], interpolation="nearest")
            wm_plane = _slice(white_matter[bounds] > 0.5, image_axis, local_index)
            if np.any(wm_plane):
                ax.contour(wm_plane, levels=[0.5], colors=["#3388ff"], linewidths=0.6)
            if row == 1:
                bad = _slice(missing[bounds], image_axis, local_index)
                ax.imshow(np.ma.masked_where(~bad, bad), cmap="Reds", vmin=0, vmax=1, alpha=0.7)
            ax.set_title(("T1 ROI" if row == 0 else "BOLD ROI / unsupported WM") + " / " + name, fontsize=9)
            ax.set_axis_off()
        ax = axes[2, column]
        ax.imshow(_slice(moving, image_axis, index), cmap="gray", vmin=limits[1][0], vmax=limits[1][1])
        # _slice uses rot90: the first remaining voxel axis is horizontal and
        # the second is reversed vertically in the displayed plane.
        remaining = [i for i in range(3) if i != image_axis]
        horizontal, vertical = remaining
        ax.add_patch(Rectangle((lower[horizontal] - 0.5, fixed.shape[vertical] - upper[vertical] - 0.5),
                               upper[horizontal] - lower[horizontal], upper[vertical] - lower[vertical],
                               fill=False, edgecolor="red", linewidth=1))
        ax.set_title("Full BOLD / selected ROI", fontsize=9)
        ax.set_axis_off()
    figure.suptitle("Signal-support discrepancy: inspect cause; red is not a failure label", fontsize=10)
    return _save_figure(figure, path)


def _voxel_shift_metrics(
    background: np.ndarray, voxel_shift: np.ndarray
) -> Dict[str, Any]:
    if background.shape != voxel_shift.shape:
        raise ValueError(
            f"EPI grid {background.shape} does not match voxel-shift grid "
            f"{voxel_shift.shape}"
        )
    positive = background[np.isfinite(background) & (background > 0)]
    threshold = 0.2 * float(np.percentile(positive, 98)) if positive.size else 0.0
    mask = np.isfinite(background) & (background > threshold)
    valid = mask & np.isfinite(voxel_shift)
    values = voxel_shift[valid]
    if not values.size:
        raise ValueError("voxel-shift map has no finite values in the EPI mask")
    absolute = np.abs(values)
    return {
        "units": "voxels",
        "mask_threshold": float(threshold),
        "mask_voxels": int(values.size),
        "median_voxel_shift": float(np.median(values)),
        "p05_voxel_shift": float(np.percentile(values, 5)),
        "p95_voxel_shift": float(np.percentile(values, 95)),
        "p95_absolute_voxel_shift": float(np.percentile(absolute, 95)),
        "max_absolute_voxel_shift": float(np.max(absolute)),
    }


def _plot_voxel_shift_mosaic(
    background: np.ndarray, voxel_shift: np.ndarray, path: Path
) -> Path:
    metrics = _voxel_shift_metrics(background, voxel_shift)
    cuts = _cut_indices(background)
    figure, axes = plt.subplots(
        3,
        7,
        figsize=(14, 6.5),
        squeeze=False,
        constrained_layout=True,
    )
    limits = _positive_limits(background)
    vmax = max(
        float(metrics["p95_absolute_voxel_shift"]),
        np.finfo(np.float32).eps,
    )
    image = None
    for row, (image_axis, orientation) in enumerate(
        ((2, "Axial"), (0, "Sagittal"), (1, "Coronal"))
    ):
        for column, index in enumerate(cuts[image_axis]):
            axis = axes[row, column]
            background_plane = _slice(background, image_axis, int(index))
            axis.imshow(
                background_plane,
                cmap="gray",
                vmin=limits[0],
                vmax=limits[1],
                interpolation="nearest",
            )
            shift_plane = _slice(voxel_shift, image_axis, int(index))
            overlay = np.ma.masked_where(
                background_plane <= float(metrics["mask_threshold"]),
                shift_plane,
            )
            image = axis.imshow(
                overlay,
                cmap="coolwarm",
                vmin=-vmax,
                vmax=vmax,
                alpha=0.72,
                interpolation="nearest",
            )
            if column == 0:
                axis.text(
                    -0.04,
                    0.5,
                    orientation,
                    transform=axis.transAxes,
                    ha="right",
                    va="center",
                    fontsize=9,
                )
            axis.set_axis_off()
    if image is not None:
        figure.colorbar(
            image,
            ax=list(axes.ravel()),
            shrink=0.72,
            label="Voxel shift (voxels)",
        )
    return _save_figure(figure, path)


def _surface_temporal_metrics(
    functional: Path,
) -> Tuple[Dict[str, Any], np.ndarray]:
    image = nib.load(str(functional))
    if len(image.shape) < 2 or image.shape[-1] < 2:
        raise ValueError(
            f"expected a surface series with at least two time points: {functional}"
        )
    data = np.asarray(image.dataobj, dtype=np.float32).reshape(-1, image.shape[-1])
    finite = np.isfinite(data)
    nonfinite_count = int(data.size - np.count_nonzero(finite))
    if nonfinite_count:
        np.nan_to_num(data, copy=False)
    epsilon = np.finfo(np.float32).eps
    finite_vertices = np.all(finite, axis=1)
    coverage = finite_vertices & np.any(np.abs(data) > epsilon, axis=1)
    temporal_mean = np.mean(data, axis=1, dtype=np.float64)
    temporal_std = np.std(data, axis=1, dtype=np.float64)
    valid = coverage & (temporal_mean > 0) & (temporal_std > epsilon)
    tsnr = np.full(data.shape[0], np.nan, dtype=np.float32)
    tsnr[valid] = (temporal_mean[valid] / temporal_std[valid]).astype(np.float32)
    values = tsnr[np.isfinite(tsnr)]
    if not values.size:
        raise ValueError(f"surface series has no valid tSNR vertices: {functional}")
    metrics = {
        "path": str(functional),
        "shape": [int(value) for value in image.shape],
        "n_vertices": int(data.shape[0]),
        "n_timepoints": int(data.shape[1]),
        "covered_vertices": int(np.count_nonzero(coverage)),
        "coverage_percent": float(100.0 * np.mean(coverage)),
        "zero_vertices_percent": float(100.0 * np.mean(~coverage)),
        "valid_tsnr_vertices": int(values.size),
        "median_tsnr": float(np.median(values)),
        "mean_tsnr": float(np.mean(values)),
        "nonfinite_values": nonfinite_count,
    }
    return metrics, tsnr


def _plot_surface_tsnr(
    tsnr: Mapping[str, np.ndarray],
    meshes: Mapping[str, Path],
    sulc: Mapping[str, Path],
    path: Path,
) -> Path:
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from nilearn.plotting import plot_surf_stat_map

    pooled = np.concatenate(
        [values[np.isfinite(values) & (values > 0)] for values in tsnr.values()]
    )
    if not pooled.size:
        raise ValueError("surface tSNR maps contain no positive finite values")
    vmax = max(float(np.percentile(pooled, 98)), np.finfo(np.float32).eps)
    figure = plt.figure(figsize=(11, 6.8), constrained_layout=True)
    axes = []
    for index, (hemi, view) in enumerate(
        (("lh", "lateral"), ("lh", "medial"), ("rh", "lateral"), ("rh", "medial")),
        start=1,
    ):
        axis = figure.add_subplot(2, 2, index, projection="3d")
        axes.append(axis)
        plot_surf_stat_map(
            surf_mesh=str(meshes[hemi]),
            stat_map=np.nan_to_num(tsnr[hemi], nan=0.0),
            bg_map=str(sulc[hemi]),
            hemi="left" if hemi == "lh" else "right",
            view=view,
            cmap="viridis",
            colorbar=False,
            darkness=None,
            symmetric_cbar=False,
            vmin=0,
            vmax=vmax,
            axes=axis,
            figure=figure,
        )
        for collection in axis.collections:
            collection.set_rasterized(True)
        axis.set_title(f"{hemi.upper()} {view}", fontsize=10)
    figure.colorbar(
        ScalarMappable(norm=Normalize(vmin=0, vmax=vmax), cmap="viridis"),
        ax=axes,
        shrink=0.62,
        label="Temporal SNR",
    )
    return _save_figure(figure, path)


def _plot_motion(
    fd: np.ndarray,
    parameters: np.ndarray,
    path: Path,
    threshold_mm: float = FD_REFERENCE_MM,
) -> Path:
    rotations = np.rad2deg(parameters[:, :3])
    translations = parameters[:, 3:6]
    figure, axes = plt.subplots(
        3,
        1,
        figsize=(11, 6.8),
        sharex=True,
        constrained_layout=True,
    )
    colors = ("#0072B2", "#D55E00", "#009E73")
    for index, color in enumerate(colors):
        axes[0].plot(translations[:, index], color=color, lw=0.9, label="xyz"[index])
        axes[1].plot(rotations[:, index], color=color, lw=0.9, label="xyz"[index])
    axes[0].set_ylabel("Translation (mm)")
    axes[1].set_ylabel("Rotation (degrees)")
    axes[0].legend(ncol=3, frameon=False, loc="upper right")
    axes[1].legend(ncol=3, frameon=False, loc="upper right")
    axes[2].plot(fd, color="#222222", lw=0.9)
    axes[2].axhline(
        threshold_mm,
        color="#CC3311",
        lw=1.0,
        ls="--",
        label=f"{threshold_mm:g} mm reference",
    )
    axes[2].set_ylabel("Power FD (mm)")
    axes[2].set_xlabel("Volume")
    axes[2].legend(frameon=False, loc="upper right")
    for axis in axes:
        axis.grid(axis="y", color="#dddddd", linewidth=0.6)
        axis.spines[["top", "right"]].set_visible(False)
    return _save_figure(figure, path)


def _plot_temporal_qc(
    temporal: TemporalQC, fd: Optional[np.ndarray], path: Path
) -> Path:
    figure = plt.figure(figsize=(11, 8.6), constrained_layout=True)
    grid = figure.add_gridspec(4, 1, height_ratios=(1, 1, 1, 3))
    axes = [figure.add_subplot(grid[index, 0]) for index in range(4)]
    if fd is not None:
        axes[0].plot(fd, color="#222222", lw=0.9)
        axes[0].axhline(FD_REFERENCE_MM, color="#CC3311", ls="--", lw=0.9)
        axes[0].set_ylabel("FD (mm)")
    else:
        axes[0].text(0.5, 0.5, "Motion parameters unavailable", ha="center")
        axes[0].set_axis_off()
    axes[1].plot(
        np.arange(1, temporal.dvars.size + 1),
        temporal.dvars,
        color="#0072B2",
        lw=0.9,
    )
    axes[1].set_ylabel("DVARS")
    axes[2].plot(temporal.global_signal, color="#009E73", lw=0.9)
    axes[2].set_ylabel("Global signal")
    image = axes[3].imshow(
        temporal.carpet,
        aspect="auto",
        cmap="gray",
        vmin=-2,
        vmax=2,
        interpolation="nearest",
    )
    axes[3].set_ylabel("Sampled voxels")
    axes[3].set_xlabel("Volume")
    figure.colorbar(image, ax=axes[3], shrink=0.7, label="Robust standardized signal")
    for axis in axes[:3]:
        axis.grid(axis="y", color="#dddddd", linewidth=0.6)
        axis.spines[["top", "right"]].set_visible(False)
    return _save_figure(figure, path)


def _load_metadata(path: Path) -> Dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _sidecar(path: Path) -> Path:
    if path.name.endswith(".nii.gz"):
        return path.with_name(path.name[:-7] + ".json")
    return path.with_suffix(".json")


def _input_table(paths: Iterable[Path]) -> str:
    items = "".join(
        f"<li><code>{html.escape(str(path))}</code></li>" for path in paths
    )
    return f"<details class='inputs'><summary>Input files</summary><ul>{items}</ul></details>"


def _inline_svg(path: Path) -> str:
    text = path.read_text(encoding="utf-8")
    start = text.find("<svg")
    return text[start:] if start >= 0 else html.escape(text)


def _metric(value: Any, digits: int = 2) -> str:
    if value is None:
        return "n/a"
    if isinstance(value, float):
        return f"{value:.{digits}f}"
    return str(value)


def _collect_existing_reports(qc_dir: Path) -> Dict[str, Any]:
    reports: Dict[str, Any] = {}
    excluded = {
        "qc_summary.json",
        "preprocessing_visual_qc.json",
    }
    for path in sorted(qc_dir.glob("*.json")):
        if path.name in excluded:
            continue
        try:
            reports[path.stem] = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError:
            reports[path.stem] = {"error": "invalid JSON"}
    return reports


def _task_rows(tasks: Sequence[Mapping[str, Any]]) -> str:
    if not tasks:
        return (
            "<tr><td colspan='3' class='muted'>No task history was available "
            "for this report run ID.</td></tr>"
        )
    return "".join(
        "<tr>"
        f"<td>{html.escape(str(task.get('stage', 'unknown')))}</td>"
        f"<td><span class='status {html.escape(str(task.get('status', 'unknown')))}'>"
        f"{html.escape(str(task.get('status', 'unknown')))}</span></td>"
        f"<td>{html.escape(str(task.get('error') or ''))}</td>"
        "</tr>"
        for task in tasks
    )


def _reportlet_html(reportlet: Reportlet) -> str:
    warning = (
        f"<p class='warning'>{html.escape(reportlet.warning)}</p>"
        if reportlet.warning
        else ""
    )
    visual = ""
    if reportlet.path and reportlet.path.is_file():
        if reportlet.alternate_path and reportlet.alternate_path.is_file():
            visual = (
                "<div class='visual comparison' "
                "title='Hover to flicker between images'>"
                f"<div class='comparison-layer'>{_inline_svg(reportlet.path)}</div>"
                "<div class='comparison-layer comparison-foreground'>"
                f"{_inline_svg(reportlet.alternate_path)}</div>"
                "</div>"
            )
        else:
            visual = f"<div class='visual'>{_inline_svg(reportlet.path)}</div>"
    return (
        "<article class='reportlet'>"
        f"<h3>{html.escape(reportlet.title)}</h3>"
        f"<p>{html.escape(reportlet.description)}</p>"
        f"{warning}{visual}{_input_table(reportlet.inputs)}"
        "</article>"
    )


def _render_html(
    *,
    run_id: str,
    subject: str,
    session: str,
    runs: Sequence[str],
    tasks: Sequence[Mapping[str, Any]],
    payload: Mapping[str, Any],
    reportlets: Sequence[Reportlet],
) -> str:
    grouped: Dict[str, List[Reportlet]] = {}
    for reportlet in reportlets:
        grouped.setdefault(reportlet.section, []).append(reportlet)

    run_metrics = payload.get("runs", {})
    overview = []
    for run in runs:
        values = run_metrics.get(run, {})
        motion = values.get("motion", {})
        temporal = values.get("temporal", {})
        distortion = values.get("voxel_shift", {})
        surface = values.get("surface_temporal", {})
        overview.append(
            "<div class='metric-group'>"
            f"<h3>Run {html.escape(run)}</h3>"
            "<dl>"
            f"<div><dt>Volumes</dt><dd>{_metric(temporal.get('n_volumes'), 0)}</dd></div>"
            f"<div><dt>Mean FD</dt><dd>{_metric(motion.get('mean_fd_mm'))} mm</dd></div>"
            f"<div><dt>FD &gt; 0.5 mm</dt><dd>{_metric(motion.get('fd_above_reference_percent'))}%</dd></div>"
            f"<div><dt>Median tSNR</dt><dd>{_metric(temporal.get('median_tsnr'))}</dd></div>"
            f"<div><dt>Median DVARS</dt><dd>{_metric(temporal.get('median_dvars'))}</dd></div>"
            f"<div><dt>Non-finite values</dt><dd>{_metric(temporal.get('nonfinite_values'), 0)}</dd></div>"
            f"<div><dt>P95 |voxel shift|</dt><dd>{_metric(distortion.get('p95_absolute_voxel_shift'))} vox</dd></div>"
            f"<div><dt>Surface tSNR</dt><dd>{_metric(surface.get('median_tsnr'))}</dd></div>"
            f"<div><dt>Surface coverage</dt><dd>{_metric(surface.get('coverage_percent'))}%</dd></div>"
            "</dl></div>"
        )

    section_order = (
        "Anatomical preprocessing",
        "Fieldmap preprocessing",
        *[f"Run {run}" for run in runs],
    )
    sections = "".join(
        "<section class='band' "
        f"id='{html.escape(section.lower().replace(' ', '-'))}'>"
        f"<div class='section-heading'><h2>{html.escape(section)}</h2></div>"
        f"<div class='section-body'>{''.join(_reportlet_html(item) for item in grouped.get(section, []))}</div>"
        "</section>"
        for section in section_order
        if grouped.get(section)
    )
    warning_items = "".join(
        f"<li>{html.escape(str(item))}</li>"
        for item in payload.get("warnings", [])
    )
    warnings = (
        f"<section class='band'><div class='section-heading'><h2>Generation warnings</h2></div>"
        f"<div class='section-body'><ul>{warning_items}</ul></div></section>"
        if warning_items
        else ""
    )
    generated = html.escape(str(payload.get("generated_at", "")))
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Preprocessing QC: {html.escape(subject)} {html.escape(session)}</title>
<style>
:root{{--ink:#182026;--muted:#59656d;--line:#d8dee2;--soft:#f4f6f7;--ok:#13795b;--warn:#a45b00;--bad:#b42318;--accent:#006d8f}}
*{{box-sizing:border-box}} body{{margin:0;color:var(--ink);font:15px/1.5 system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;background:#fff}}
header{{background:#182026;color:#fff;padding:2rem max(1.25rem,calc((100vw - 1180px)/2)) 1.6rem;border-bottom:5px solid #00a087}}
header h1{{margin:0 0 .4rem;font-size:1.8rem;letter-spacing:0}} header p{{margin:.2rem 0;color:#dce4e7}}
nav{{position:sticky;top:0;z-index:2;background:#fff;border-bottom:1px solid var(--line);padding:.7rem max(1.25rem,calc((100vw - 1180px)/2));overflow-x:auto;white-space:nowrap}}
nav a{{color:var(--accent);margin-right:1.2rem;text-decoration:none;font-weight:650}}
main{{max-width:1180px;margin:0 auto;padding:1.25rem}}
.notice{{border-left:4px solid var(--warn);background:#fff7e6;padding:.9rem 1rem;margin:.5rem 0 1.5rem}}
.metrics{{display:grid;grid-template-columns:repeat(auto-fit,minmax(250px,1fr));gap:1px;background:var(--line);border:1px solid var(--line);margin-bottom:1.5rem}}
.metric-group{{background:#fff;padding:1rem}} .metric-group h3{{margin:0 0 .7rem;font-size:1rem}}
dl{{margin:0}} dl div{{display:flex;justify-content:space-between;gap:1rem;padding:.22rem 0}} dt{{color:var(--muted)}} dd{{margin:0;font-variant-numeric:tabular-nums;font-weight:650}}
.band{{border-top:1px solid var(--line);padding:1.6rem 0;display:grid;grid-template-columns:minmax(170px,240px) minmax(0,1fr);gap:2rem}}
.section-heading h2{{position:sticky;top:4.2rem;margin:0;font-size:1.15rem;letter-spacing:0}}
.reportlet{{padding:0 0 1.8rem;margin:0 0 1.8rem;border-bottom:1px solid var(--line)}} .reportlet:last-child{{border-bottom:0;margin-bottom:0}}
.reportlet h3{{margin:0 0 .35rem;font-size:1.08rem}} .reportlet p{{margin:.25rem 0 .8rem;color:var(--muted)}}
.visual{{border:1px solid var(--line);padding:.5rem;background:#fff;overflow-x:auto}} .visual svg{{display:block;width:100%;height:auto;max-height:780px}}
.comparison{{position:relative;overflow:hidden}} .comparison-layer{{width:100%}}
.comparison-layer svg{{max-height:none}} .comparison-foreground{{position:absolute;inset:.5rem}}
@keyframes flickerAnimation{{0%{{opacity:1}}100%{{opacity:0}}}}
.comparison-foreground{{animation:1s ease-in-out 0s alternate none infinite paused flickerAnimation}}
.comparison:hover .comparison-foreground{{animation-play-state:running}}
.warning{{color:var(--bad)!important;background:#fff1f0;border-left:3px solid var(--bad);padding:.65rem .8rem}}
.inputs{{margin-top:.7rem;color:var(--muted)}} .inputs ul{{overflow-wrap:anywhere}} code{{font-size:.86em}}
table{{border-collapse:collapse;width:100%}} th,td{{text-align:left;border-bottom:1px solid var(--line);padding:.58rem .65rem;vertical-align:top}} th{{background:var(--soft)}}
.status{{font-weight:700}} .status.completed{{color:var(--ok)}} .status.failed{{color:var(--bad)}} .status.running{{color:var(--warn)}}
.muted,footer{{color:var(--muted)}} footer{{padding:1rem 0 2rem;border-top:1px solid var(--line);font-size:.9rem}}
@media(max-width:760px){{.band{{grid-template-columns:1fr;gap:.8rem}}.section-heading h2{{position:static}}header{{padding:1.4rem 1.25rem}}}}
@media print{{nav{{display:none}}.band{{display:block}}.section-heading h2{{position:static;margin-bottom:1rem}}}}
</style>
</head>
<body>
<header>
  <h1>fMRI preprocessing quality control</h1>
  <p>{html.escape(subject)} / {html.escape(session)} / run ID {html.escape(run_id)}</p>
  <p>Included functional runs: {html.escape(", ".join(runs))}</p>
</header>
<nav><a href="#overview">Overview</a><a href="#visual-review">Visual review</a><a href="#execution">Execution</a></nav>
<main>
<section id="overview">
  <div class="notice"><strong>Visual review required.</strong> These metrics and images are descriptive quality-control aids. They do not constitute an automatic scientific pass/fail decision.</div>
  <div class="metrics">{''.join(overview)}</div>
</section>
<div id="visual-review">{sections}</div>
{warnings}
<section class="band" id="execution">
  <div class="section-heading"><h2>Pipeline execution</h2></div>
  <div class="section-body">
    <p class="muted">Task completion is operational status and is separate from image quality.</p>
    <table><thead><tr><th>Stage</th><th>Status</th><th>Error</th></tr></thead><tbody>{_task_rows(tasks)}</tbody></table>
  </div>
</section>
<footer>Generated {generated}. Reportlets are embedded in this HTML; no server or external assets are required.</footer>
</main>
</body>
</html>"""


def _safe_reportlet(
    reportlets: List[Reportlet],
    warnings: List[str],
    *,
    section: str,
    title: str,
    description: str,
    inputs: Sequence[Path],
    build: Callable[[], Path],
) -> Optional[Path]:
    missing = [path for path in inputs if not path.is_file()]
    if missing:
        message = "Missing input: " + ", ".join(str(path) for path in missing)
        warnings.append(f"{section} / {title}: {message}")
        reportlets.append(
            Reportlet(
                section=section,
                title=title,
                description=description,
                warning=message,
                inputs=tuple(inputs),
            )
        )
        return None
    try:
        path = build()
    except Exception as error:
        message = f"{type(error).__name__}: {error}"
        warnings.append(f"{section} / {title}: {message}")
        reportlets.append(
            Reportlet(
                section=section,
                title=title,
                description=description,
                warning=message,
                inputs=tuple(inputs),
            )
        )
        return None
    reportlets.append(
        Reportlet(
            section=section,
            title=title,
            description=description,
            path=path,
            inputs=tuple(inputs),
        )
    )
    return path


def _safe_comparison_reportlet(
    reportlets: List[Reportlet],
    warnings: List[str],
    *,
    section: str,
    title: str,
    description: str,
    inputs: Sequence[Path],
    build: Callable[[], Tuple[Path, Path]],
) -> Optional[Tuple[Path, Path]]:
    missing = [path for path in inputs if not path.is_file()]
    if missing:
        message = "Missing input: " + ", ".join(str(path) for path in missing)
        warnings.append(f"{section} / {title}: {message}")
        reportlets.append(
            Reportlet(
                section=section,
                title=title,
                description=description,
                warning=message,
                inputs=tuple(inputs),
            )
        )
        return None
    try:
        reference_path, moving_path = build()
    except Exception as error:
        message = f"{type(error).__name__}: {error}"
        warnings.append(f"{section} / {title}: {message}")
        reportlets.append(
            Reportlet(
                section=section,
                title=title,
                description=description,
                warning=message,
                inputs=tuple(inputs),
            )
        )
        return None
    reportlets.append(
        Reportlet(
            section=section,
            title=title,
            description=description,
            path=reference_path,
            alternate_path=moving_path,
            inputs=tuple(inputs),
        )
    )
    return reference_path, moving_path


def write_preprocessing_qc_report(
    config: Any,
    *,
    run_id: str,
    tasks: Sequence[Mapping[str, Any]],
    runs: Optional[Sequence[str]] = None,
) -> List[Path]:
    """Generate metrics, SVG reportlets, summary JSON, and one self-contained HTML."""

    data = config.data if hasattr(config, "data") else config
    subject = str(data["selection"]["subjects"][0])
    session = str(data["selection"]["sessions"][0])
    task = str(data["selection"]["tasks"][0])
    selected_runs = list(runs or data["selection"]["runs"])
    unknown_runs = sorted(set(selected_runs) - set(data["selection"]["runs"]))
    if unknown_runs:
        raise ValueError(
            "QC runs are not present in configuration: " + ", ".join(unknown_runs)
        )

    outputs = data["outputs"]
    qc_dir = Path(outputs["qc_dir"])
    reportlet_dir = qc_dir / "reportlets" / subject / session
    qc_dir.mkdir(parents=True, exist_ok=True)
    reportlet_dir.mkdir(parents=True, exist_ok=True)
    resolver = BidsResolver(outputs["bids_dir"])
    warnings: List[str] = []
    reportlets: List[Reportlet] = []
    generated_paths: List[Path] = []
    payload: Dict[str, Any] = {
        "schema_version": 1,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "run_id": run_id,
        "subject": subject,
        "session": session,
        "included_runs": selected_runs,
        "visual_review_required": True,
        "automatic_scientific_pass": None,
        "runs": {},
        "warnings": warnings,
    }

    selector = data["anatomical"]["t1_selector"]
    if selector["strategy"] == "shared_session_preprocessed":
        t1 = Path(selector["t1_path"])
        anatomy_dir = Path(selector["preproc_dir"])
    else:
        t1 = resolver.one(
            subject=subject,
            session=session,
            datatype="anat",
            suffix="T1w",
        )
        anatomy_dir = (
            Path(outputs["preproc_dir"]) / subject / session / "anat_fieldmap"
        )
    fieldmap_dir = (
        Path(outputs["preproc_dir"]) / subject / session / "anat_fieldmap"
    )
    t1_brain = anatomy_dir / "T1_brain.nii.gz"
    gm_mask = anatomy_dir / "T1_gm_mask.nii.gz"
    wm_mask = anatomy_dir / "T1_wmseg.nii.gz"
    fmap_magnitude = fieldmap_dir / "fmap_mag_brain.nii.gz"
    fmap_rads = fieldmap_dir / "fmap_rads.nii.gz"
    subjects_dir = Path(data["freesurfer"]["subjects_dir"])
    recon_name = str(data["freesurfer"]["subject_mapping"].get(subject, subject))
    recon_dir = subjects_dir / recon_name
    fs_brainmask = recon_dir / "mri" / "brainmask.mgz"
    fs_ribbon = recon_dir / "mri" / "ribbon.mgz"
    surface_space = str(data["surface"]["space"])
    surface_template = subjects_dir / surface_space
    surface_meshes = {
        hemi: surface_template / "surf" / f"{hemi}.inflated"
        for hemi in ("lh", "rh")
    }
    surface_sulc = {
        hemi: surface_template / "surf" / f"{hemi}.sulc"
        for hemi in ("lh", "rh")
    }
    surface_root = (
        Path(outputs["surface_dir"]) / "functional" / subject / session
    )

    path = _safe_reportlet(
        reportlets,
        warnings,
        section="Anatomical preprocessing",
        title="T1 brain extraction",
        description=(
            "The original T1-weighted image and brain-extracted result are shown "
            "on matched central slices. Inspect the brain boundary for tissue loss "
            "or retained non-brain signal."
        ),
        inputs=(t1, t1_brain),
        build=lambda: _plot_image_rows(
            (
                ("Original T1w", _canonical_volume(t1), "gray"),
                ("Brain extracted", _canonical_volume(t1_brain), "gray"),
            ),
            reportlet_dir / "anat-brain-extraction.svg",
            shared_limits=True,
        ),
    )
    if path:
        generated_paths.append(path)
    path = _safe_reportlet(
        reportlets,
        warnings,
        section="Anatomical preprocessing",
        title="Tissue masks",
        description=(
            "Gray-matter and white-matter mask contours are overlaid on the "
            "brain-extracted T1 image."
        ),
        inputs=(t1_brain, gm_mask, wm_mask),
        build=lambda: _plot_contours(
            _canonical_volume(t1_brain),
            (
                ("Gray matter", _canonical_volume(gm_mask), "#E69F00"),
                ("White matter", _canonical_volume(wm_mask), "#56B4E9"),
            ),
            reportlet_dir / "anat-tissue-masks.svg",
        ),
    )
    if path:
        generated_paths.append(path)

    def build_freesurfer_reconstruction() -> Path:
        brainmask = _canonical_volume(fs_brainmask)
        ribbon = _canonical_volume(fs_ribbon)
        if brainmask.shape != ribbon.shape:
            raise ValueError(
                f"brainmask grid {brainmask.shape} does not match ribbon grid "
                f"{ribbon.shape}"
            )
        ribbon_labels = np.rint(ribbon).astype(np.int16) % 39
        white = ribbon_labels == 2
        pial = ribbon_labels >= 2
        return _plot_registration_mosaic(
            brainmask,
            reportlet_dir / "anat-freesurfer-ribbon.svg",
            cuts=_cut_indices(brainmask),
            contours=(
                ("White surface", white, "#0000ff"),
                ("Pial surface", pial, "#ff0000"),
            ),
        )

    path = _safe_reportlet(
        reportlets,
        warnings,
        section="Anatomical preprocessing",
        title="FreeSurfer surface reconstruction",
        description=(
            "FreeSurfer white (blue) and pial (red) boundaries are overlaid "
            "on brainmask.mgz using seven cuts in each orientation, following "
            "the NiReports ribbon convention. Inspect boundary placement, "
            "especially near dura, orbitofrontal cortex, and temporal poles."
        ),
        inputs=(fs_brainmask, fs_ribbon),
        build=build_freesurfer_reconstruction,
    )
    if path:
        generated_paths.append(path)

    path = _safe_reportlet(
        reportlets,
        warnings,
        section="Fieldmap preprocessing",
        title="Prepared fieldmap",
        description=(
            "The phase-difference fieldmap in rad/s is overlaid on the "
            "brain-extracted magnitude image. Inspect coverage, discontinuities, "
            "and extreme values near the brain."
        ),
        inputs=(fmap_magnitude, fmap_rads),
        build=lambda: _plot_fieldmap(
            _canonical_volume(fmap_magnitude),
            _canonical_volume(fmap_rads),
            reportlet_dir / "fieldmap-rads.svg",
        ),
    )
    if path:
        generated_paths.append(path)

    for run in selected_runs:
        section = f"Run {run}"
        raw = resolver.one(
            subject=subject,
            session=session,
            datatype="func",
            suffix="bold",
            task=task,
            run=run,
        )
        metadata_path = _sidecar(raw)
        run_dir = (
            Path(outputs["preproc_dir"]) / subject / session / f"run-{run}"
        )
        stc = run_dir / "f_skip_stc.nii.gz"
        motion_corrected = run_dir / "f_skip_stc_mc.nii.gz"
        motion_parameters = run_dir / "f_skip_stc_mc.nii.gz.par"
        native_reference = run_dir / "f_skip_stc_mc.nii.gz_mean_reg.nii.gz"
        voxel_shift = (
            run_dir / "f_skip_stc_mc_fm_fieldmaprads2epi_shift.nii.gz"
        )
        registered_reference = run_dir / "f_skip_stc_mc_fm_1vol.nii.gz"
        warped = run_dir / "f_skip_stc_mc_fm.nii.gz"
        downsampled = run_dir / "f_downsampled.nii.gz"
        surface_functional = {
            hemi: surface_root / f"run-{run}" / f"{hemi}.func.fs5.nii.gz"
            for hemi in ("lh", "rh")
        }
        run_payload: Dict[str, Any] = {
            "inputs": {
                "raw_bold": str(raw),
                "slice_timing_corrected": str(stc),
                "motion_corrected": str(motion_corrected),
                "native_epi_reference": str(native_reference),
                "voxel_shift_map": str(voxel_shift),
                "registered_epi_reference": str(registered_reference),
                "final_bold": str(downsampled),
                "surface_bold": {
                    hemi: str(path) for hemi, path in surface_functional.items()
                },
            }
        }
        payload["runs"][run] = run_payload
        if metadata_path.is_file():
            metadata = _load_metadata(metadata_path)
            run_payload["acquisition"] = {
                **_nifti_info(raw),
                "repetition_time_seconds": metadata.get("RepetitionTime"),
                "phase_encoding_direction": metadata.get(
                    "PhaseEncodingDirection"
                ),
                "effective_echo_spacing_seconds": metadata.get(
                    "EffectiveEchoSpacing"
                ),
                "slice_timing_entries": len(metadata.get("SliceTiming", [])),
            }
        else:
            warnings.append(f"{section}: missing BOLD metadata {metadata_path}")

        def build_slice_timing() -> Path:
            raw_data, stc_data = _canonical_pair(raw, stc)
            difference = np.abs(stc_data - raw_data)
            denominator = max(float(np.percentile(np.abs(raw_data), 98)), 1e-8)
            run_payload["slice_timing"] = {
                "reference_volume": int(nib.load(str(raw)).shape[3] // 2),
                "median_absolute_difference": float(np.median(difference)),
                "p95_absolute_difference": float(np.percentile(difference, 95)),
                "p95_difference_percent_of_p98_signal": float(
                    100.0 * np.percentile(difference, 95) / denominator
                ),
            }
            return _plot_image_rows(
                (
                    ("Raw BOLD", raw_data, "gray"),
                    ("Slice-time corrected", stc_data, "gray"),
                    ("Absolute difference", difference, "magma"),
                ),
                reportlet_dir / f"run-{run}-slice-timing.svg",
                shared_limits=False,
            )

        path = _safe_reportlet(
            reportlets,
            warnings,
            section=section,
            title="Slice-timing correction",
            description=(
                "A central-volume snapshot before and after slice-timing "
                "correction is shown with its absolute difference. This checks "
                "gross artifacts and input/output alignment; the temporal "
                "operation is not judged from one image alone."
            ),
            inputs=(raw, stc),
            build=build_slice_timing,
        )
        if path:
            generated_paths.append(path)

        fd: Optional[np.ndarray] = None
        parameters: Optional[np.ndarray] = None
        if motion_parameters.is_file():
            try:
                fd, motion_metrics, parameters = compute_framewise_displacement(
                    motion_parameters
                )
                run_payload["motion"] = motion_metrics
                motion_path = _plot_motion(
                    fd,
                    parameters,
                    reportlet_dir / f"run-{run}-motion.svg",
                )
                reportlets.append(
                    Reportlet(
                        section=section,
                        title="Head motion and framewise displacement",
                        description=(
                            "MCFLIRT translation and rotation traces are shown "
                            "with Power FD. The 0.5 mm line is a visual reference, "
                            "not an automatic exclusion rule."
                        ),
                        path=motion_path,
                        inputs=(motion_parameters,),
                    )
                )
                generated_paths.append(motion_path)
            except Exception as error:
                message = f"{type(error).__name__}: {error}"
                warnings.append(f"{section} / motion: {message}")
                reportlets.append(
                    Reportlet(
                        section=section,
                        title="Head motion and framewise displacement",
                        description="Motion traces could not be generated.",
                        warning=message,
                        inputs=(motion_parameters,),
                    )
                )
        else:
            message = f"Missing input: {motion_parameters}"
            warnings.append(f"{section} / motion: {message}")
            reportlets.append(
                Reportlet(
                    section=section,
                    title="Head motion and framewise displacement",
                    description="Motion traces could not be generated.",
                    warning=message,
                    inputs=(motion_parameters,),
                )
            )

        path = _safe_reportlet(
            reportlets,
            warnings,
            section=section,
            title="Motion-correction snapshot",
            description=(
                "The same central time point is shown before and after MCFLIRT. "
                "Use this together with the motion traces to inspect resampling "
                "artifacts and gross alignment failures."
            ),
            inputs=(stc, motion_corrected),
            build=lambda stc=stc, motion_corrected=motion_corrected, run=run: (
                lambda pair: _plot_image_rows(
                    (
                        ("Before MCFLIRT", pair[0], "gray"),
                        ("After MCFLIRT", pair[1], "gray"),
                    ),
                    reportlet_dir / f"run-{run}-motion-correction.svg",
                    shared_limits=True,
                )
            )(_canonical_pair(stc, motion_corrected)),
        )
        if path:
            generated_paths.append(path)

        def build_voxel_shift() -> Path:
            epi_data, shift_data = _canonical_pair(
                native_reference, voxel_shift
            )
            run_payload["voxel_shift"] = {
                **_nifti_info(voxel_shift),
                **_voxel_shift_metrics(epi_data, shift_data),
            }
            return _plot_voxel_shift_mosaic(
                epi_data,
                shift_data,
                reportlet_dir / f"run-{run}-voxel-shift.svg",
            )

        path = _safe_reportlet(
            reportlets,
            warnings,
            section=section,
            title="Susceptibility distortion field",
            description=(
                "The epi_reg voxel-shift map is overlaid on the native mean EPI "
                "using seven cuts in each orientation. Values are displacements "
                "along the phase-encoding direction in voxels; inspect coverage, "
                "sign, and focal extreme shifts."
            ),
            inputs=(native_reference, voxel_shift),
            build=build_voxel_shift,
        )
        if path:
            generated_paths.append(path)

        def build_bold_to_t1_registration() -> Tuple[Path, Path]:
            t1_data, epi_data = _canonical_pair(
                t1_brain, registered_reference
            )
            wm_data = _canonical_volume(wm_mask)
            if wm_data.shape != t1_data.shape:
                raise ValueError(
                    f"white-matter grid {wm_data.shape} does not match T1 grid "
                    f"{t1_data.shape}"
                )
            cuts = _cut_indices(t1_data)
            contours = (("White matter", wm_data > 0.5, "#0000ff"),)
            return (
                _plot_registration_mosaic(
                    t1_data,
                    reportlet_dir / f"run-{run}-bold-to-t1-fixed.svg",
                    cuts=cuts,
                    contours=contours,
                ),
                _plot_registration_mosaic(
                    epi_data,
                    reportlet_dir / f"run-{run}-bold-to-t1-moving.svg",
                    cuts=cuts,
                    contours=contours,
                ),
            )

        comparison_paths = _safe_comparison_reportlet(
            reportlets,
            warnings,
            section=section,
            title="BOLD-to-T1 registration",
            description=(
                "The distortion-corrected EPI reference and brain-extracted T1 "
                "share 21 matched cuts and independently estimated brightness. "
                "Hover over the mosaic for the NiReports-style one-second "
                "flicker; the blue contour is the T1 white-matter boundary."
            ),
            inputs=(t1_brain, wm_mask, registered_reference),
            build=build_bold_to_t1_registration,
        )
        if comparison_paths:
            generated_paths.extend(comparison_paths)

        def build_paired_registration() -> Path:
            fixed, moving = _canonical_pair(t1_brain, registered_reference)
            return _plot_registration_paired(
                fixed, moving, _canonical_volume(wm_mask),
                reportlet_dir / f"run-{run}-bold-to-t1-paired.svg",
            )

        path = _safe_reportlet(
            reportlets, warnings, section=section,
            title="BOLD-to-T1 matched detail",
            description=("Matched axial, coronal and sagittal slices: T1 above BOLD. "
                         "Blue lines mark the fixed T1 white-matter boundary, "
                         "not the outer brain edge. Full mosaics are retained above."),
            inputs=(t1_brain, wm_mask, registered_reference),
            build=build_paired_registration,
        )
        if path:
            generated_paths.append(path)

        def build_registration_geometry() -> Path:
            from .geometry import compute_registration_geometry, load_registration_volumes
            fixed, moving, white_matter, affine = load_registration_volumes(
                t1_brain, registered_reference, wm_mask
            )
            geometry = compute_registration_geometry(fixed, moving, white_matter, affine)
            run_payload["registration_geometry"] = {
                **geometry.metrics, "regions": geometry.regions,
                "interpretation": "Descriptive signal-support check; not an automatic pass/fail.",
            }
            return _plot_registration_geometry(
                fixed, moving, white_matter, geometry,
                reportlet_dir / f"run-{run}-registration-geometry.svg",
            )

        path = _safe_reportlet(
            reportlets, warnings, section=section,
            title="Registration signal-support geometry",
            description=("Fixed white matter outside BOLD signal support is highlighted in red. "
                         "A selected region is shown with T1/BOLD detail and full-slice context. "
                         "Discrepancy may reflect misregistration, dropout or coverage; "
                         "these descriptive metrics do not automatically release or reject a run."),
            inputs=(t1_brain, wm_mask, registered_reference), build=build_registration_geometry,
        )
        if path:
            generated_paths.append(path)

        path = _safe_reportlet(
            reportlets,
            warnings,
            section=section,
            title="Final 2 mm resampling",
            description=(
                "The registered high-resolution BOLD snapshot and final 2 mm "
                "output are shown side by side. Different matrix sizes are "
                "expected; inspect coverage, orientation, and interpolation "
                "artifacts."
            ),
            inputs=(warped, downsampled),
            build=lambda warped=warped, downsampled=downsampled, run=run: (
                _plot_image_rows(
                    (
                        ("Registered high resolution", _canonical_volume(warped), "gray"),
                        ("Final 2 mm", _canonical_volume(downsampled), "gray"),
                    ),
                    reportlet_dir / f"run-{run}-resampling.svg",
                    shared_limits=False,
                )
            ),
        )
        if path:
            generated_paths.append(path)

        if downsampled.is_file():
            try:
                temporal = compute_temporal_metrics(downsampled)
                run_payload["temporal"] = temporal.metrics
                temporal_path = _plot_temporal_qc(
                    temporal,
                    fd,
                    reportlet_dir / f"run-{run}-temporal.svg",
                )
                tsnr_path = _plot_image_rows(
                    (("Temporal SNR", temporal.tsnr, "viridis"),),
                    reportlet_dir / f"run-{run}-tsnr.svg",
                )
                reportlets.extend(
                    (
                        Reportlet(
                            section=section,
                            title="Temporal signals and carpet plot",
                            description=(
                                "FD, DVARS, global signal, and a deterministic "
                                "sample of standardized voxel time series are "
                                "aligned by volume. Abrupt vertical structure can "
                                "indicate motion or acquisition artifacts."
                            ),
                            path=temporal_path,
                            inputs=(downsampled,),
                        ),
                        Reportlet(
                            section=section,
                            title="Temporal SNR",
                            description=(
                                "Voxelwise temporal mean divided by temporal "
                                "standard deviation in the automatically derived "
                                "BOLD mask."
                            ),
                            path=tsnr_path,
                            inputs=(downsampled,),
                        ),
                    )
                )
                generated_paths.extend((temporal_path, tsnr_path))
                del temporal
            except Exception as error:
                message = f"{type(error).__name__}: {error}"
                warnings.append(f"{section} / temporal QC: {message}")
                reportlets.append(
                    Reportlet(
                        section=section,
                        title="Temporal signals, carpet plot, and tSNR",
                        description="Temporal QC could not be generated.",
                        warning=message,
                        inputs=(downsampled,),
                    )
                )
        else:
            message = f"Missing input: {downsampled}"
            warnings.append(f"{section} / temporal QC: {message}")
            reportlets.append(
                Reportlet(
                    section=section,
                    title="Temporal signals, carpet plot, and tSNR",
                    description="Temporal QC could not be generated.",
                    warning=message,
                    inputs=(downsampled,),
                )
            )

        surface_expected = data["glm"]["mode"] == "surface_first"
        if surface_expected or any(
            path.is_file() for path in surface_functional.values()
        ):

            def build_surface_temporal() -> Path:
                hemisphere_metrics: Dict[str, Any] = {}
                surface_tsnr: Dict[str, np.ndarray] = {}
                for hemi in ("lh", "rh"):
                    metrics, values = _surface_temporal_metrics(
                        surface_functional[hemi]
                    )
                    hemisphere_metrics[hemi] = metrics
                    surface_tsnr[hemi] = values
                pooled = np.concatenate(
                    [
                        values[np.isfinite(values)]
                        for values in surface_tsnr.values()
                    ]
                )
                total_vertices = sum(
                    int(metrics["n_vertices"])
                    for metrics in hemisphere_metrics.values()
                )
                covered_vertices = sum(
                    int(metrics["covered_vertices"])
                    for metrics in hemisphere_metrics.values()
                )
                run_payload["surface_temporal"] = {
                    "space": surface_space,
                    "hemispheres": hemisphere_metrics,
                    "n_vertices": total_vertices,
                    "covered_vertices": covered_vertices,
                    "coverage_percent": float(
                        100.0 * covered_vertices / total_vertices
                    ),
                    "valid_tsnr_vertices": int(pooled.size),
                    "median_tsnr": float(np.median(pooled)),
                    "mean_tsnr": float(np.mean(pooled)),
                    "nonfinite_values": sum(
                        int(metrics["nonfinite_values"])
                        for metrics in hemisphere_metrics.values()
                    ),
                }
                return _plot_surface_tsnr(
                    surface_tsnr,
                    surface_meshes,
                    surface_sulc,
                    reportlet_dir / f"run-{run}-surface-tsnr.svg",
                )

            path = _safe_reportlet(
                reportlets,
                warnings,
                section=section,
                title=f"Projected surface tSNR ({surface_space})",
                description=(
                    "Temporal SNR from the actual left/right projected BOLD "
                    "series is shown on inflated lateral and medial surfaces. "
                    "Coverage and zero-vertex fractions are recorded per "
                    "hemisphere in preprocessing_visual_qc.json."
                ),
                inputs=(
                    surface_functional["lh"],
                    surface_functional["rh"],
                    surface_meshes["lh"],
                    surface_meshes["rh"],
                    surface_sulc["lh"],
                    surface_sulc["rh"],
                ),
                build=build_surface_temporal,
            )
            if path:
                generated_paths.append(path)

    metrics_path = _write_json(
        qc_dir / "preprocessing_visual_qc.json", payload
    )
    existing_reports = _collect_existing_reports(qc_dir)
    execution_tasks = [
        task for task in tasks if task.get("stage") != "qc_report"
    ]
    summary = {
        "run_id": run_id,
        "subject": subject,
        "session": session,
        "tasks": execution_tasks,
        "reports": {
            **existing_reports,
            "preprocessing_visual_qc": payload,
        },
        "valid": all(
            task.get("status") == "completed" for task in execution_tasks
        ),
        "visual_review_required": True,
        "automatic_scientific_pass": None,
    }
    summary_path = _write_json(qc_dir / "qc_summary.json", summary)
    html_path = qc_dir / "qc_report.html"
    html_path.write_text(
        _render_html(
            run_id=run_id,
            subject=subject,
            session=session,
            runs=selected_runs,
            tasks=execution_tasks,
            payload=payload,
            reportlets=reportlets,
        ),
        encoding="utf-8",
    )
    return [
        summary_path,
        metrics_path,
        html_path,
        *generated_paths,
    ]
