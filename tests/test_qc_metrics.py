"""Tests for quantitative QC metrics (FD reuse, standardized DVARS)."""

import numpy as np
import nibabel as nib
import pytest

from fmri_pipeline.qc.metrics import (
    compute_standardized_dvars,
    _ar1_yule_walker_rows,
    _robust_voxel_sd,
)


def _write_4d(path, rng, n_volumes=120, shape=(12, 12, 12), spike_at=None):
    data = rng.normal(100.0, 5.0, size=shape + (n_volumes,)).astype(np.float32)
    if spike_at is not None:
        data[..., spike_at] += 80.0
    image = nib.Nifti1Image(data, np.eye(4))
    nib.save(image, path)
    return path


def test_stddvars_median_near_one_for_white_noise(tmp_path):
    rng = np.random.default_rng(7)
    path = _write_4d(tmp_path / "bold.nii.gz", rng)
    std_dvars, raw_dvars, metrics = compute_standardized_dvars(path)
    assert metrics["n_volumes"] == 120
    # White noise matches the AR(1)-prediction model: median close to 1.
    assert abs(metrics["median_std_dvars"] - 1.0) < 0.15
    assert metrics["stddvars_above_threshold_count"] >= 0


def test_stddvars_detects_injected_spike_volume(tmp_path):
    rng = np.random.default_rng(11)
    clean = _write_4d(tmp_path / "clean.nii.gz", rng)
    _, _, clean_metrics = compute_standardized_dvars(clean)
    spiked = _write_4d(tmp_path / "spiked.nii.gz", rng, spike_at=60)
    std_dvars, _, spiked_metrics = compute_standardized_dvars(spiked)
    assert (
        spiked_metrics["stddvars_above_threshold_percent"]
        > clean_metrics["stddvars_above_threshold_percent"]
    )
    # The difference volume (t=60 vs t=59) must be among the flagged ones.
    assert std_dvars[59] > 1.5


def test_stddvars_rejects_bad_inputs(tmp_path):
    rng = np.random.default_rng(3)
    flat = tmp_path / "flat.nii.gz"
    nib.save(nib.Nifti1Image(rng.normal(size=(8, 8, 8)), np.eye(4)), flat)
    with pytest.raises(ValueError):
        compute_standardized_dvars(flat)

    nonfinite = tmp_path / "nonfinite.nii.gz"
    data = rng.normal(100.0, 5.0, size=(8, 8, 8, 20)).astype(np.float32)
    data[4, 4, 4, 5] = np.nan
    nib.save(nib.Nifti1Image(data, np.eye(4)), nonfinite)
    with pytest.raises(ValueError):
        compute_standardized_dvars(nonfinite)


def test_partition_matches_percentile_lower():
    rng = np.random.default_rng(5)
    values = rng.normal(size=(200, 97)) * rng.uniform(0.5, 2, size=(200, 1))
    expected = (
        np.percentile(values, 75, axis=1, method="lower")
        - np.percentile(values, 25, axis=1, method="lower")
    ) / 1.349
    np.testing.assert_array_equal(_robust_voxel_sd(values), expected)


def test_ar1_rows_match_per_row_reference():
    rng = np.random.default_rng(9)
    matrix = rng.normal(size=(50, 40))
    reference = []
    for row in matrix:
        centered = row - row.mean()
        r0 = np.dot(centered, centered) / len(row)
        r1 = np.dot(centered[:-1], centered[1:]) / len(row)
        reference.append(r1 / r0)
    np.testing.assert_allclose(
        _ar1_yule_walker_rows(matrix), np.array(reference), rtol=1e-12
    )
