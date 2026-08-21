"""Run-level quantitative QC metrics for fMRI preprocessing.

Pure computation only: no plotting, no report rendering. The visual report
module (``fmri_pipeline.qc.report``) consumes these functions.

The standardized DVARS implementation follows Nichols (2013), "Notes on
creating a standardized version of DVARS", and replicates the numerical
behavior of ``nipype.algorithms.confounds.compute_dvars`` so that the
conventional ``stdDVARS > 1.5`` outlier threshold remains meaningful.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import nibabel as nib
import numpy as np


FD_RADIUS_MM = 50.0
FD_REFERENCE_MM = 0.5

STD_DVARS_THRESHOLD = 1.5
DVARS_INTENSITY_NORMALIZATION = 1000.0


@dataclass
class TemporalQC:
    metrics: Dict[str, Any]
    tsnr: np.ndarray
    dvars: np.ndarray
    global_signal: np.ndarray
    carpet: np.ndarray


def _nifti_info(path: Path) -> Dict[str, Any]:
    image = nib.load(str(path))
    return {
        "path": str(path),
        "shape": [int(value) for value in image.shape],
        "voxel_size_mm": [
            float(value) for value in image.header.get_zooms()[:3]
        ],
    }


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


def _ar1_yule_walker_rows(x: np.ndarray) -> np.ndarray:
    """Row-wise lag-1 AR coefficients from biased Yule-Walker estimates.

    Vectorized equivalent of calling ``nitime.algorithms.AR_est_YW(row, 1)``
    on each row of ``x``.
    """

    centered = x - x.mean(axis=1, keepdims=True)
    n = centered.shape[1]
    r0 = np.einsum("ij,ij->i", centered, centered) / n
    r1 = np.einsum("ij,ij->i", centered[:, :-1], centered[:, 1:]) / n
    coefficients = np.zeros(centered.shape[0], dtype=np.float64)
    valid = r0 > np.finfo(np.float64).eps
    coefficients[valid] = r1[valid] / r0[valid]
    return coefficients


def _robust_voxel_sd(values: np.ndarray) -> np.ndarray:
    """Robust per-voxel standard deviation: IQR / 1.349 with lower interpolation.

    Matches FSL's and nipype's convention for DVARS standardization. Uses a
    single ``np.partition`` pass, which is equivalent to
    ``np.percentile(..., method="lower")`` but substantially faster on wide
    voxel-by-volume matrices.
    """

    n = values.shape[1]
    index_75 = int(0.75 * (n - 1))
    index_25 = int(0.25 * (n - 1))
    partitioned = np.partition(values, [index_25, index_75], axis=1)
    p75 = partitioned[:, index_75]
    p25 = partitioned[:, index_25]
    return (p75 - p25) / 1.349


def compute_standardized_dvars(
    functional: Path,
    *,
    mask: Optional[np.ndarray] = None,
    intensity_normalization: float = DVARS_INTENSITY_NORMALIZATION,
    remove_zero_variance: bool = False,
    variance_tol: float = 0.0,
    threshold: float = STD_DVARS_THRESHOLD,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, Any]]:
    """Compute raw and standardized DVARS from a motion-corrected 4D BOLD run.

    Returns ``(std_dvars, raw_dvars, metrics)`` where ``std_dvars`` follows
    Nichols (2013): the root-mean-square temporal difference across voxels is
    divided by the mean predicted difference standard deviation derived from
    each voxel's robust SD and lag-1 autocorrelation. ``metrics`` carries the
    fraction of volumes above ``threshold`` for decision rules.
    """

    image = nib.load(str(functional))
    if len(image.shape) != 4 or image.shape[3] < 2:
        raise ValueError(
            f"expected a 4D BOLD series with at least two volumes: {functional}"
        )
    data = np.asarray(image.dataobj, dtype=np.float32)
    if not np.isfinite(data).all():
        raise ValueError(f"non-finite values in BOLD series: {functional}")

    if mask is None:
        mean_image = np.mean(data, axis=3, dtype=np.float64).astype(np.float32)
        positive = mean_image[mean_image > 0]
        if not positive.size:
            raise ValueError(
                f"no positive temporal mean signal found in {functional}"
            )
        mask_threshold = 0.2 * float(np.percentile(positive, 98))
        mask = mean_image > mask_threshold
    mask = np.asarray(mask, dtype=bool)
    if mask.shape != data.shape[:3]:
        raise ValueError("mask shape does not match BOLD spatial shape")
    if int(np.count_nonzero(mask)) < 10:
        raise ValueError(f"automated BOLD mask is empty or implausibly small: {functional}")

    timeseries = data[mask, :].astype(np.float64)

    if intensity_normalization:
        median_signal = float(np.median(timeseries))
        if median_signal <= 0:
            raise ValueError(
                f"non-positive median signal; cannot normalize: {functional}"
            )
        timeseries *= intensity_normalization / median_signal

    voxel_sd = _robust_voxel_sd(timeseries)
    if remove_zero_variance:
        keep = voxel_sd > variance_tol
        if int(np.count_nonzero(keep)) < 10:
            raise ValueError(
                f"too few variable voxels for DVARS standardization: {functional}"
            )
        timeseries = timeseries[keep, :]
        voxel_sd = voxel_sd[keep]

    demeaned = timeseries - np.mean(timeseries, axis=1, keepdims=True)
    ar1 = _ar1_yule_walker_rows(demeaned)
    predicted_diff_sd = np.sqrt(2.0 * (1.0 - ar1)) * voxel_sd
    mean_predicted_diff_sd = float(np.mean(predicted_diff_sd))
    if mean_predicted_diff_sd <= np.finfo(np.float64).eps:
        raise ValueError(
            f"degenerate predicted difference SD; cannot standardize: {functional}"
        )

    differences = np.diff(timeseries, axis=1)
    raw_dvars = np.sqrt(np.mean(np.square(differences), axis=0))
    std_dvars = raw_dvars / mean_predicted_diff_sd

    metrics = {
        "n_volumes": int(image.shape[3]),
        "mask_voxels": int(timeseries.shape[0]),
        "intensity_normalization": float(intensity_normalization),
        "mean_predicted_diff_sd": mean_predicted_diff_sd,
        "median_std_dvars": float(np.median(std_dvars)),
        "max_std_dvars": float(np.max(std_dvars)),
        "stddvars_above_threshold_count": int(
            np.count_nonzero(std_dvars > threshold)
        ),
        "stddvars_above_threshold_percent": float(
            100.0 * np.mean(std_dvars > threshold)
        ),
        "stddvars_threshold": float(threshold),
        "source_path": str(functional),
    }
    return (
        std_dvars.astype(np.float32),
        raw_dvars.astype(np.float32),
        metrics,
    )
