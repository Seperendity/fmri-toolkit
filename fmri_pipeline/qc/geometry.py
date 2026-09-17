"""Independent, descriptive BOLD/T1 signal-support geometry checks.

This is not a registration optimizer, brain segmentation, or calibrated failure
probability. Missing BOLD support can reflect displacement, dropout or coverage.
Thresholds must be frozen on development data and used only to request review.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, List, Tuple

import nibabel as nib
import numpy as np
from scipy import ndimage


@dataclass(frozen=True)
class GeometrySettings:
    signal_fraction: float = 0.2
    signal_percentile: float = 98.0
    tolerance_mm: float = 2.0
    sample_step: int = 2
    roi_padding_mm: float = 8.0

    def validate(self) -> None:
        for name in (
            "signal_fraction",
            "signal_percentile",
            "tolerance_mm",
            "roi_padding_mm",
        ):
            value = getattr(self, name)
            if isinstance(value, bool) or not np.isfinite(value) or value <= 0:
                raise ValueError(f"{name} must be positive and finite")
        if self.signal_fraction >= 1 or self.signal_percentile > 100:
            raise ValueError("invalid signal-support threshold settings")
        if (
            isinstance(self.sample_step, bool)
            or not isinstance(self.sample_step, int)
            or self.sample_step < 1
        ):
            raise ValueError("sample_step must be a positive integer")


@dataclass
class RegistrationGeometry:
    metrics: Dict[str, Any]
    support: np.ndarray
    unsupported_wm: np.ndarray
    regions: List[Dict[str, Any]]


def load_registration_volumes(fixed: Path, moving: Path, white_matter: Path) -> Tuple:
    """Require matching physical grids, not merely matching array dimensions."""
    images = [
        nib.as_closest_canonical(nib.load(str(p)))
        for p in (fixed, moving, white_matter)
    ]
    for im in images:
        if len(im.shape) != 3 or im.header.get_xyzt_units()[0] != "mm":
            raise ValueError(
                "registration geometry requires 3D images with millimetre units"
            )
        if im.shape != images[0].shape or not np.allclose(
            im.affine, images[0].affine, atol=1e-4, rtol=0
        ):
            raise ValueError("registration geometry requires identical physical grids")
    return (
        *(np.asarray(im.dataobj, dtype=np.float32) for im in images),
        images[0].affine.copy(),
    )


def compute_registration_geometry(
    fixed: np.ndarray,
    moving: np.ndarray,
    white_matter: np.ndarray,
    affine: np.ndarray,
    settings: GeometrySettings = GeometrySettings(),
) -> RegistrationGeometry:
    """Measure fixed WM lying outside a thresholded BOLD signal-support region.

    Threshold comes from the entire moving volume. Distances are measured on a
    deterministic decimated grid, with spacing in mm. No shift labels, model
    verdicts or previous sessions are inputs. Geometry errors raise ValueError.
    """
    settings.validate()
    if (
        fixed.ndim != 3
        or fixed.shape != moving.shape
        or fixed.shape != white_matter.shape
    ):
        raise ValueError("registration volumes must have the same 3D shape")
    if not all(np.isfinite(a).all() for a in (fixed, moving, white_matter, affine)):
        raise ValueError("nonfinite registration input")
    if affine.shape != (4, 4) or not np.allclose(affine[3], [0, 0, 0, 1]):
        raise ValueError("invalid voxel-to-world affine")
    axes = affine[:3, :3]
    spacing = np.linalg.norm(axes, axis=0)
    if np.any(spacing <= 0) or not np.allclose(
        axes.T @ axes, np.diag(spacing**2), atol=1e-5
    ):
        raise ValueError("distance check requires orthogonal physical voxel axes")
    step = settings.sample_step
    slices = (slice(None, None, step),) * 3
    wm = white_matter[slices] > 0.5
    if np.count_nonzero(wm) < 10:
        raise ValueError("white-matter mask is empty or too small")
    if np.mean(fixed[slices][wm] <= 0) > 0.02:
        raise ValueError("white-matter mask lies outside fixed brain support")
    positive = moving[moving > 0]
    if positive.size < 10:
        raise ValueError("BOLD has insufficient positive signal")
    threshold = settings.signal_fraction * float(
        np.percentile(positive, settings.signal_percentile)
    )
    support = moving[slices] > threshold
    if not np.any(support):
        raise ValueError("BOLD signal-support region is empty")
    distance = ndimage.distance_transform_edt(~support, sampling=spacing * step)
    wm_distance = distance[wm]
    unsupported = wm & (distance > settings.tolerance_mm)
    metrics = {
        "method": "wm_signal_support_v1",
        "settings": asdict(settings),
        "signal_threshold": threshold,
        "sample_spacing_mm": (spacing * step).tolist(),
        "sampled_wm_voxels": int(wm.sum()),
        "wm_outside_support_fraction": float(np.mean(~support[wm])),
        "wm_beyond_tolerance_fraction": float(
            np.mean(wm_distance > settings.tolerance_mm)
        ),
        "wm_mean_distance_mm": float(np.mean(wm_distance)),
        "wm_p95_distance_mm": float(np.percentile(wm_distance, 95)),
    }
    labels, count = ndimage.label(unsupported)
    sizes = np.bincount(labels.ravel())
    sizes[0] = 0
    # Bounded evidence selection: at most three connected regions, deterministic
    # tie breaking, no model code execution and no synthetic condition inputs.
    ranked = sorted(range(1, count + 1), key=lambda i: (-int(sizes[i]), i))[:3]
    regions = []
    for label in ranked:
        points = np.argwhere(labels == label)
        peak = points[int(np.argmax(distance[tuple(points.T)]))]
        padding = np.ceil(settings.roi_padding_mm / spacing).astype(int)
        lower = np.maximum(points.min(axis=0) * step - padding, 0)
        upper = np.minimum((points.max(axis=0) + 1) * step + padding, fixed.shape)
        center = peak * step
        regions.append(
            {
                "sampled_voxels": int(sizes[label]),
                "bounds_voxel": [lower.tolist(), upper.tolist()],
                "center_voxel": center.tolist(),
                "center_ras_mm": (affine @ np.r_[center, 1])[:3].tolist(),
                "maximum_distance_mm": float(distance[tuple(peak)]),
            }
        )
    return RegistrationGeometry(metrics, support, unsupported, regions)


def geometry_review_status(metrics: Dict[str, Any], threshold: float) -> str:
    """A no-flag result is not permission to release data."""
    if (
        isinstance(threshold, bool)
        or not np.isfinite(threshold)
        or not 0 < threshold < 1
    ):
        raise ValueError("review threshold must be strictly between zero and one")
    score = metrics.get("wm_beyond_tolerance_fraction")
    if (
        isinstance(score, bool)
        or not isinstance(score, (float, int))
        or not np.isfinite(score)
        or not 0 <= score <= 1
    ):
        raise ValueError("invalid geometry score")
    return "REVIEW" if score > threshold else "NO_GEOMETRIC_FLAG"


def combine_registration_review(geometry_status: str, visual_verdict: str) -> str:
    """Conservative experimental routing; never return an automatic PASS."""
    if geometry_status not in ("REVIEW", "NO_GEOMETRIC_FLAG", "ERROR", "NOT_AVAILABLE"):
        raise ValueError("unknown geometry status")
    if visual_verdict not in ("PASS", "REVIEW", "FAIL", "ERROR", "NOT_AVAILABLE"):
        raise ValueError("unknown visual verdict")
    return (
        "NO_FLAG"
        if geometry_status == "NO_GEOMETRIC_FLAG" and visual_verdict == "PASS"
        else "REVIEW"
    )
