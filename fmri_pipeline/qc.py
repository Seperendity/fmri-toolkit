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

from .bids_resolver import BidsResolver


FD_RADIUS_MM = 50.0
FD_REFERENCE_MM = 0.5


@dataclass
class TemporalQC:
    metrics: Dict[str, Any]
    tsnr: np.ndarray
    dvars: np.ndarray
    global_signal: np.ndarray
    carpet: np.ndarray


@dataclass
class Reportlet:
    section: str
    title: str
    description: str
    path: Optional[Path] = None
    warning: Optional[str] = None
    inputs: Tuple[Path, ...] = ()


def _write_json(path: Path, payload: object) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)
    return path


def _nifti_info(path: Path) -> Dict[str, Any]:
    image = nib.load(str(path))
    return {
        "path": str(path),
        "shape": [int(value) for value in image.shape],
        "voxel_size_mm": [
            float(value) for value in image.header.get_zooms()[:3]
        ],
    }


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


def _save_figure(figure: plt.Figure, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(
        path,
        format="svg",
        bbox_inches="tight",
        facecolor="white",
        metadata={"Date": None},
    )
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


def compute_framewise_displacement(
    motion_parameters: Path,
    *,
    radius_mm: float = FD_RADIUS_MM,
    threshold_mm: float = FD_REFERENCE_MM,
) -> Tuple[np.ndarray, Dict[str, Any], np.ndarray]:
    """Compute Power FD from FSL MCFLIRT parameters.

    MCFLIRT columns are rotations in radians followed by translations in mm.
    """

    parameters = np.loadtxt(motion_parameters, dtype=np.float64)
    if parameters.ndim == 1:
        parameters = parameters.reshape(1, -1)
    if parameters.ndim != 2 or parameters.shape[1] != 6:
        raise ValueError(
            f"motion parameter file must have six columns: {motion_parameters}"
        )
    differences = np.vstack(
        [np.zeros((1, 6), dtype=np.float64), np.diff(parameters, axis=0)]
    )
    fd = (
        np.abs(differences[:, 3:6]).sum(axis=1)
        + radius_mm * np.abs(differences[:, 0:3]).sum(axis=1)
    )
    rotations_degrees = np.rad2deg(parameters[:, 0:3])
    translations = parameters[:, 3:6]
    metrics = {
        "n_volumes": int(parameters.shape[0]),
        "fd_radius_mm": float(radius_mm),
        "fd_reference_mm": float(threshold_mm),
        "mean_fd_mm": float(np.mean(fd)),
        "median_fd_mm": float(np.median(fd)),
        "max_fd_mm": float(np.max(fd)),
        "fd_above_reference_count": int(np.count_nonzero(fd > threshold_mm)),
        "fd_above_reference_percent": float(
            100.0 * np.mean(fd > threshold_mm)
        ),
        "max_absolute_translation_mm": float(np.max(np.abs(translations))),
        "max_absolute_rotation_degrees": float(
            np.max(np.abs(rotations_degrees))
        ),
    }
    return fd.astype(np.float32), metrics, parameters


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


def compute_temporal_metrics(
    functional: Path, *, max_carpet_voxels: int = 600
) -> TemporalQC:
    """Compute descriptive temporal QC from one final preprocessed BOLD run."""

    image = nib.as_closest_canonical(nib.load(str(functional)))
    if len(image.shape) != 4 or image.shape[3] < 2:
        raise ValueError(f"expected a 4D BOLD series with at least two volumes: {functional}")
    data = np.asarray(image.dataobj, dtype=np.float32)
    finite = np.isfinite(data)
    nonfinite_count = int(data.size - np.count_nonzero(finite))
    if nonfinite_count:
        np.nan_to_num(data, copy=False)

    mean_image = np.mean(data, axis=3, dtype=np.float64).astype(np.float32)
    std_image = np.std(data, axis=3, dtype=np.float64).astype(np.float32)
    positive = mean_image[np.isfinite(mean_image) & (mean_image > 0)]
    if not positive.size:
        raise ValueError(f"no positive temporal mean signal found in {functional}")
    mask_threshold = 0.2 * float(np.percentile(positive, 98))
    mask = np.isfinite(mean_image) & (mean_image > mask_threshold)
    if np.count_nonzero(mask) < 10:
        raise ValueError(f"automated BOLD mask is empty or implausibly small: {functional}")

    tsnr = np.zeros(mean_image.shape, dtype=np.float32)
    valid_std = mask & (std_image > np.finfo(np.float32).eps)
    tsnr[valid_std] = mean_image[valid_std] / std_image[valid_std]
    timeseries = np.asarray(data[mask, :], dtype=np.float32)
    del data

    global_signal = np.mean(timeseries, axis=0, dtype=np.float64)
    sum_squared = np.zeros(timeseries.shape[1] - 1, dtype=np.float64)
    block_size = 32768
    for start in range(0, timeseries.shape[0], block_size):
        difference = np.diff(timeseries[start : start + block_size], axis=1)
        sum_squared += np.einsum(
            "ij,ij->j", difference, difference, dtype=np.float64
        )
    dvars = np.sqrt(sum_squared / timeseries.shape[0])

    voxel_means = np.mean(timeseries, axis=1)
    order = np.argsort(voxel_means)
    sample_count = min(int(max_carpet_voxels), timeseries.shape[0])
    sample_indices = order[
        np.linspace(0, len(order) - 1, sample_count, dtype=np.int64)
    ]
    carpet = timeseries[sample_indices].astype(np.float32, copy=True)
    carpet -= np.median(carpet, axis=1, keepdims=True)
    scale = np.std(carpet, axis=1, keepdims=True)
    scale[scale <= np.finfo(np.float32).eps] = 1.0
    carpet = np.clip(carpet / scale, -3.0, 3.0)
    mask_tsnr = tsnr[mask & np.isfinite(tsnr)]

    metrics = {
        **_nifti_info(functional),
        "n_volumes": int(image.shape[3]),
        "mask_threshold": float(mask_threshold),
        "mask_voxels": int(np.count_nonzero(mask)),
        "nonfinite_values": nonfinite_count,
        "median_tsnr": float(np.median(mask_tsnr)),
        "mean_tsnr": float(np.mean(mask_tsnr)),
        "median_dvars": float(np.median(dvars)),
        "max_dvars": float(np.max(dvars)),
        "global_signal_mean": float(np.mean(global_signal)),
        "global_signal_std": float(np.std(global_signal)),
        "dvars_units": "BOLD intensity units",
    }
    return TemporalQC(
        metrics=metrics,
        tsnr=tsnr,
        dvars=dvars.astype(np.float32),
        global_signal=global_signal.astype(np.float32),
        carpet=carpet,
    )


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
    visual = (
        f"<div class='visual'>{_inline_svg(reportlet.path)}</div>"
        if reportlet.path and reportlet.path.is_file()
        else ""
    )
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
        pre_sdc = run_dir / "f_skip_stc_mc_fm_epi_reg_1vol.nii.gz"
        post_sdc = run_dir / "f_skip_stc_mc_fm_1vol.nii.gz"
        warped = run_dir / "f_skip_stc_mc_fm.nii.gz"
        downsampled = run_dir / "f_downsampled.nii.gz"
        run_payload: Dict[str, Any] = {
            "inputs": {
                "raw_bold": str(raw),
                "slice_timing_corrected": str(stc),
                "motion_corrected": str(motion_corrected),
                "pre_sdc_reference": str(pre_sdc),
                "post_sdc_reference": str(post_sdc),
                "final_bold": str(downsampled),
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

        path = _safe_reportlet(
            reportlets,
            warnings,
            section=section,
            title="Distortion correction and EPI-to-T1 registration",
            description=(
                "The EPI reference immediately before and after the fieldmap "
                "correction/registration result is shown in T1 space. Inspect "
                "frontal and temporal regions, brain boundaries, and left-right "
                "orientation."
            ),
            inputs=(t1, pre_sdc, post_sdc),
            build=lambda t1=t1, pre_sdc=pre_sdc, post_sdc=post_sdc, run=run: (
                _plot_registration(
                    _canonical_volume(t1),
                    _canonical_volume(pre_sdc),
                    _canonical_volume(post_sdc),
                    reportlet_dir / f"run-{run}-sdc-registration.svg",
                )
            ),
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
