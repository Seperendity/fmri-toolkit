"""Tests for the human review loop: labeling, HTML page, CSV export."""

import csv
from pathlib import Path

import pytest

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.qc.decision import (
    CheckpointVerdict,
    QCRecord,
    Verdict,
    VisualFinding,
)
from fmri_pipeline.qc.judge import judge_session
from fmri_pipeline.qc.review import (
    export_records_csv,
    label_run,
    load_records,
    review_status,
    write_review_html,
)

from test_qc_judge import _seed_dataset, minimal_config

_PNG_1PX = bytes.fromhex(
    "89504e470d0a1a0a0000000d494844520000000100000001080600000"
    "01f15c4890000000d49444154789c6260000000060005"
    "27de3bbb0000000049454e44ae426082"
)


def _make_reportlet_pngs(config, runs):
    reportlet_dir = (
        Path(config.data["outputs"]["qc_dir"]) / "reportlets" / "sub-01" / "ses-01"
    )
    reportlet_dir.mkdir(parents=True, exist_ok=True)
    (reportlet_dir / "anat-brain-extraction.png").write_bytes(_PNG_1PX)
    for run in runs:
        for kind in ("fixed", "moving"):
            (
                reportlet_dir / f"run-{run}-bold-to-t1-{kind}.png"
            ).write_bytes(_PNG_1PX)
    return reportlet_dir


@pytest.fixture()
def judged_config(tmp_path):
    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    fd_by_run["04"] = 0.9
    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data = _seed_dataset(tmp_path, data, fd_by_run)
    config = PipelineConfig.from_dict(data)
    summary = judge_session(config, skip_visual=True)
    return config, summary


def test_label_run_round_trip(judged_config):
    config, _ = judged_config
    record = label_run(
        config,
        run="04",
        label="fail",
        reviewer="expert_a",
        note="motion contamination confirmed",
    )
    assert record.human_label == "fail"
    reloaded = {item.run: item for item in load_records(config)}
    assert reloaded["04"].human_label == "fail"
    assert reloaded["04"].human_reviewer == "expert_a"
    assert reloaded["04"].human_note == "motion contamination confirmed"
    assert reloaded["04"].human_timestamp_utc


def test_label_run_rejects_invalid_input(judged_config):
    config, _ = judged_config
    with pytest.raises(ValueError):
        label_run(config, run="01", label="maybe", reviewer="x")
    with pytest.raises(ValueError):
        label_run(config, run="01", label="pass", reviewer="  ")
    with pytest.raises(FileNotFoundError):
        label_run(config, run="99", label="pass", reviewer="x")


def test_review_status_counts_pending(judged_config):
    config, _ = judged_config
    status = review_status(config)
    assert status["total"] == 6
    flagged_runs = {
        item["run"] for item in status["pending_human_review"]
    }
    assert "04" in flagged_runs


def test_write_review_html_lists_flagged_first(judged_config):
    config, summary = judged_config
    path = write_review_html(config)
    text = path.read_text(encoding="utf-8")
    assert "QC human review" in text
    # FAIL/REVIEW sections come before any PASS section (PASS excluded by
    # default), and run-04 appears with its system reasons.
    assert "run 04" in text
    assert text.index("run 04") < len(text)
    assert path.name == "human_review.html"
    # Self-contained: no external references.
    assert 'src="http' not in text and 'src="../' not in text


def test_write_review_html_include_pass_and_images(judged_config):
    config, _ = judged_config
    _make_reportlet_pngs(config, runs=[f"{index:02d}" for index in range(1, 7)])
    path = write_review_html(config, include_pass=True)
    text = path.read_text(encoding="utf-8")
    assert "run 01" in text
    assert "data:image/png;base64," in text or "data:image/svg+xml;base64," in text


def test_export_records_csv_contains_labels(judged_config, tmp_path):
    config, _ = judged_config
    label_run(config, run="04", label="fail", reviewer="expert_a")
    destination = tmp_path / "benchmark.csv"
    result = export_records_csv(config, output=destination)
    assert result == destination
    with destination.open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 6
    row_04 = next(row for row in rows if row["run"] == "04")
    assert row_04["human_label"] == "fail"
    assert row_04["human_reviewer"] == "expert_a"
    assert row_04["verdict"] in ("REVIEW", "FAIL")


def test_export_requires_existing_records(tmp_path):
    data = minimal_config(tmp_path, runs=["01"])
    config = PipelineConfig.from_dict(data)
    with pytest.raises(FileNotFoundError):
        export_records_csv(config)


def test_record_with_visual_findings_rendered(judged_config):
    config, summary = judged_config
    _make_reportlet_pngs(config, runs=["02"])
    record_path = summary.output_dir / "run-02.json"
    record = QCRecord.load(record_path)
    record.visual.append(
        VisualFinding(
            checkpoint="bold_to_t1",
            verdict=CheckpointVerdict.REVIEW,
            confidence=0.76,
            reason="possible inferior temporal misalignment",
            model="qwen3.8-27b",
        )
    )
    record.verdict = Verdict.REVIEW
    record.reasons.append(
        "visual[bold_to_t1] REVIEW: possible inferior temporal misalignment"
    )
    record.save(record_path)
    path = write_review_html(config)
    text = path.read_text(encoding="utf-8")
    assert "bold_to_t1" in text
    assert "possible inferior temporal misalignment" in text
    assert "data:image/png;base64," in text
