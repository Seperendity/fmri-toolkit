"""Tests for within-session robust anomaly detection."""

import math

from fmri_pipeline.qc.anomaly import (
    detect_session_anomalies,
    robust_z,
)


def test_robust_z_basic_properties():
    values = [1.0, 1.1, 0.9, 1.05, 0.95, 1.0, 1.2]
    z, median, mad, note = robust_z(1.0, values)
    assert note is None
    assert median == 1.0
    assert mad > 0
    assert abs(z) < 0.5
    outlier_z, _, _, _ = robust_z(5.0, values)
    assert outlier_z > 3


def test_robust_z_degenerate_mad():
    identical = [2.0] * 6
    z, _, _, note = robust_z(2.0, identical)
    assert z == 0.0 and note is None
    z_up, _, _, note_up = robust_z(3.0, identical)
    assert math.isinf(z_up) and z_up > 0 and "upward" in note_up
    z_down, _, _, _ = robust_z(1.0, identical)
    assert math.isinf(z_down) and z_down < 0


def test_detects_planted_outlier_run():
    run_metrics = {
        f"{index:02d}": {"mean_fd_mm": 0.08} for index in range(1, 8)
    }
    run_metrics["04"] = {"mean_fd_mm": 0.9}
    results = detect_session_anomalies(run_metrics)
    assert results["04"].metrics["mean_fd_mm"].flagged
    assert not results["01"].metrics["mean_fd_mm"].flagged
    assert results["04"].group_size == 7


def test_skips_small_groups_with_reason():
    run_metrics = {
        "01": {"mean_fd_mm": 0.08},
        "02": {"mean_fd_mm": 0.09},
        "03": {"mean_fd_mm": 5.0},
    }
    results = detect_session_anomalies(run_metrics)
    for run, result in results.items():
        assert not result.metrics["mean_fd_mm"].flagged
        assert result.skipped_reason and result.skipped_reason.startswith("skipped")


def test_handles_missing_metrics_gracefully():
    run_metrics = {
        f"{index:02d}": {"mean_fd_mm": 0.08} for index in range(1, 7)
    }
    run_metrics["03"] = {}
    results = detect_session_anomalies(run_metrics)
    entry = results["03"].metrics["mean_fd_mm"]
    assert not entry.flagged
    assert entry.note == "metric unavailable"


def test_one_sided_only_flags_high_values():
    run_metrics = {
        f"{index:02d}": {"mean_fd_mm": 0.5} for index in range(1, 7)
    }
    run_metrics["06"] = {"mean_fd_mm": 0.01}
    results = detect_session_anomalies(run_metrics)
    assert not results["06"].metrics["mean_fd_mm"].flagged
