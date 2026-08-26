"""Tests for batch-level QC judging and the cross-session dashboard."""

import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest
import yaml

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.qc.batch_judge import (
    BATCH_REPORT_BASENAME,
    DASHBOARD_BASENAME,
    judge_batch,
    render_batch_dashboard_html,
)
from fmri_pipeline.qc.decision import Verdict
from fmri_pipeline.qc.review import write_review_html

from test_qc_judge import minimal_config


def _session_config(tmp_path, session, fd_by_run):
    """Build one seeded session: config on disk + fake preproc/QC tree."""

    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data["selection"]["sessions"] = [session]
    work = tmp_path / "work" / session
    for key in (
        "bids_dir",
        "preproc_dir",
        "glm_dir",
        "surface_dir",
        "masked_beta_dir",
        "qc_dir",
        "logs_dir",
    ):
        # Keep the conventional last path segment (e.g. ".../qc").
        leaf = Path(data["outputs"][key]).name
        data["outputs"][key] = str(work / leaf)
    data["outputs"]["state_db"] = str(work / "state.sqlite")
    data["dataset"]["id"] = f"test_{session}"

    qc_dir = Path(data["outputs"]["qc_dir"])
    preproc_root = Path(data["outputs"]["preproc_dir"])
    qc_dir.mkdir(parents=True)
    runs_payload = {}
    rng = np.random.default_rng(13)
    volumes = 60
    for run, mean_fd in fd_by_run.items():
        run_dir = preproc_root / "sub-01" / session / f"run-{run}"
        run_dir.mkdir(parents=True)
        bold_data = rng.normal(100.0, 5.0, size=(8, 8, 8, volumes)).astype(
            np.float32
        )
        if mean_fd is not None and mean_fd > 0.5:
            bold_data[..., 30] += 120.0
        nib.save(
            nib.Nifti1Image(bold_data, np.eye(4)),
            run_dir / "f_skip_stc_mc.nii.gz",
        )
        runs_payload[run] = {
            "motion": {
                "n_volumes": volumes,
                "mean_fd_mm": mean_fd,
                "fd_above_reference_percent": (
                    25.0 if (mean_fd or 0) > 0.5 else 1.0
                ),
            }
        }
    payload = {
        "schema_version": 1,
        "generated_at": "2026-08-21T00:00:00Z",
        "subject": "sub-01",
        "session": session,
        "runs": runs_payload,
    }
    (qc_dir / "preprocessing_visual_qc.json").write_text(json.dumps(payload))

    config_path = work / "pipeline.yaml"
    PipelineConfig.from_dict(data).save(config_path)
    return config_path


def _batch_manifest(tmp_path, session_configs):
    """Write a batch.yaml whose sessions point at prepared configs."""

    work = tmp_path / "work"
    sessions = []
    for index, (_name, config_path) in enumerate(sorted(session_configs.items()), 1):
        config = PipelineConfig.from_file(config_path)
        sessions.append(
            {
                "session": config.data["selection"]["sessions"][0],
                "acquisition_time": f"2026010{index}000000",
                "time_source": "dicom_metadata",
                "source_dir": str(tmp_path / "source"),
                "runs": list(config.data["selection"]["runs"]),
                "has_t1": index == 1,
                "t1_source": "dicom" if index == 1 else "shared_ses-01",
                "anatomy_source_session": "ses-01",
                "design_path": None,
                "design_status": "missing",
                "config": str(config_path),
            }
        )
    payload = {
        "schema_version": 1,
        "subject": "sub-01",
        "data_root": str(tmp_path / "source"),
        "workdir": str(work),
        "anatomy_session": "ses-01",
        "batch_execution": {},
        "review": {"session_order": "confirmed", "confirmed_by": "tester"},
        "sessions": sessions,
    }
    batch_path = work / "batch.yaml"
    with batch_path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, sort_keys=False)
    return batch_path


@pytest.fixture()
def two_session_batch(tmp_path):
    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    fd_by_run["04"] = 0.9
    ses01 = _session_config(tmp_path, "ses-01", dict(fd_by_run))
    ses02 = _session_config(tmp_path, "ses-02", dict(fd_by_run))
    batch_path = _batch_manifest(tmp_path, {"ses-01": ses01, "ses-02": ses02})
    return tmp_path, batch_path


def test_judge_batch_covers_every_session(two_session_batch):
    tmp_path, batch_path = two_session_batch
    report = judge_batch(batch_path, skip_visual=True)

    assert report["valid"] is True
    assert report["requested_sessions"] == ["ses-01", "ses-02"]
    statuses = {
        result["session"]: result["status"] for result in report["results"]
    }
    assert statuses == {"ses-01": "judged", "ses-02": "judged"}
    assert len(report["runs"]) == 12

    flagged = [
        row for row in report["runs"]
        if row["verdict"] in (Verdict.REVIEW.value, Verdict.FAIL.value)
    ]
    assert [row["session"] for row in flagged] == ["ses-01", "ses-02"]
    assert all(row["run"] == "04" for row in flagged)

    # Aggregate artifacts live next to batch.yaml.
    report_json = batch_path.with_name(BATCH_REPORT_BASENAME)
    dashboard = batch_path.with_name(DASHBOARD_BASENAME)
    assert report_json.exists() and dashboard.exists()
    persisted = json.loads(report_json.read_text(encoding="utf-8"))
    assert persisted["valid"] is True
    text = dashboard.read_text(encoding="utf-8")
    assert "ses-01" in text and "ses-02" in text
    assert "FAIL first, then REVIEW" in text

    # Per-session records stay in each session-private qc dir.
    for session in ("ses-01", "ses-02"):
        records_dir = tmp_path / "work" / session / "qc" / "qc_judge"
        assert len(list(records_dir.glob("run-*.json"))) == 6


def test_judge_batch_dashboard_links_review_pages(two_session_batch):
    _tmp_path, batch_path = two_session_batch
    judge_batch(batch_path, skip_visual=True)

    # Build ses-01's human-review page from the saved session config.
    data = json.loads(
        batch_path.with_name(BATCH_REPORT_BASENAME).read_text(encoding="utf-8")
    )
    records_dir = next(
        result["records_dir"] for result in data["results"]
        if result["session"] == "ses-01"
    )
    config_path = Path(records_dir).parent.parent / "pipeline.yaml"
    page = write_review_html(PipelineConfig.from_file(config_path))
    assert Path(page).exists()

    report = judge_batch(batch_path, skip_visual=True, force=True)
    link = report["review_links"]["ses-01"]
    assert link.endswith("human_review.html")
    dashboard = batch_path.with_name(DASHBOARD_BASENAME).read_text("utf-8")
    assert f'href="{link}"' in dashboard


def test_judge_batch_skips_sessions_without_payload(two_session_batch):
    tmp_path, batch_path = two_session_batch
    stale = (
        tmp_path / "work" / "ses-02" / "qc" / "preprocessing_visual_qc.json"
    )
    stale.unlink()

    report = judge_batch(batch_path, skip_visual=True)

    assert report["valid"] is True
    statuses = {
        result["session"]: result["status"] for result in report["results"]
    }
    assert statuses == {"ses-01": "judged", "ses-02": "skipped"}
    skipped = next(
        result for result in report["results"]
        if result["status"] == "skipped"
    )
    assert "build-qc-report" in skipped["reason"]
    assert len(report["runs"]) == 6
    assert set(row["session"] for row in report["runs"]) == {"ses-01"}


def test_judge_batch_respects_session_selection(two_session_batch):
    _tmp_path, batch_path = two_session_batch
    report = judge_batch(batch_path, sessions=["ses-02"], skip_visual=True)

    assert report["requested_sessions"] == ["ses-02"]
    assert len(report["results"]) == 1
    assert report["results"][0]["status"] == "judged"
    assert set(row["session"] for row in report["runs"]) == {"ses-02"}


def test_judge_batch_rejects_unknown_sessions(two_session_batch):
    _tmp_path, batch_path = two_session_batch
    with pytest.raises(ValueError, match="absent from the batch"):
        judge_batch(batch_path, sessions=["ses-09"], skip_visual=True)


def test_judge_batch_reports_config_drift_as_failed(two_session_batch):
    tmp_path, batch_path = two_session_batch
    payload = yaml.safe_load(batch_path.read_text(encoding="utf-8"))
    for item in payload["sessions"]:
        if item["session"] == "ses-02":
            item["runs"] = ["01", "02"]
    with batch_path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, sort_keys=False)

    report = judge_batch(batch_path, skip_visual=True)

    assert report["valid"] is False
    failed = next(
        result for result in report["results"]
        if result["session"] == "ses-02"
    )
    assert failed["status"] == "failed"
    assert "drift" in failed["error"]
    # The healthy session is still judged.
    judged = next(result for result in report["results"])
    assert judged["status"] == "judged"


def test_dashboard_rows_sorted_fail_first():
    rows = [
        {"session": "ses-01", "run": "01", "verdict": "PASS",
         "mean_fd_mm": 0.08, "fd_above_reference_percent": 1.0,
         "stddvars_above_threshold_percent": 0.5, "anomaly_flags": "",
         "visual_verdicts": "", "human_label": "", "reasons": ""},
        {"session": "ses-02", "run": "03", "verdict": "FAIL",
         "mean_fd_mm": 0.9, "fd_above_reference_percent": 30.0,
         "stddvars_above_threshold_percent": 20.0, "anomaly_flags": "",
         "visual_verdicts": "", "human_label": "fail", "reasons": "a | b"},
        {"session": "ses-01", "run": "05", "verdict": "REVIEW",
         "mean_fd_mm": None, "fd_above_reference_percent": None,
         "stddvars_above_threshold_percent": None, "anomaly_flags": "mean_fd_mm",
         "visual_verdicts": "", "human_label": "", "reasons": ""},
    ]
    html_text = render_batch_dashboard_html(rows)
    fail_pos = html_text.index("row-fail")
    review_pos = html_text.index("row-review")
    pass_pos = html_text.index("row-pass")
    assert fail_pos < review_pos < pass_pos
    assert "3 runs" not in html_text  # counts line only lists non-empty groups
    assert "1 FAIL, 1 REVIEW, 1 PASS" in html_text
    assert "1/3 labeled" in html_text
    # Missing metrics render as an en dash instead of "None".
    assert "&ndash;" in html_text
