"""Table-driven tests for the PASS/REVIEW/FAIL decision engine and QCRecord."""

import json

import pytest

from fmri_pipeline.qc.decision import (
    CheckpointVerdict,
    QCRecord,
    Verdict,
    VisualFinding,
    decide_verdict,
)

CLEAN_METRICS = {
    "mean_fd_mm": 0.08,
    "fd_above_reference_percent": 1.0,
    "stddvars_above_threshold_percent": 0.9,
}


def case(name, **kwargs):
    return name, kwargs


CASES = [
    case(
        "clean run passes",
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        expected=Verdict.PASS,
    ),
    case(
        "high mean FD reviews",
        metrics={**CLEAN_METRICS, "mean_fd_mm": 0.4},
        anomaly_flags={},
        expected=Verdict.REVIEW,
        reason_fragment="mean FD",
    ),
    case(
        "high FD percentage reviews",
        metrics={**CLEAN_METRICS, "fd_above_reference_percent": 12.0},
        anomaly_flags={},
        expected=Verdict.REVIEW,
        reason_fragment="FD>0.5mm",
    ),
    case(
        "high DVARS percentage reviews",
        metrics={**CLEAN_METRICS, "stddvars_above_threshold_percent": 6.0},
        anomaly_flags={},
        expected=Verdict.REVIEW,
        reason_fragment="stdDVARS",
    ),
    case(
        "concordant extremes fail",
        metrics={
            **CLEAN_METRICS,
            "mean_fd_mm": 0.7,
            "fd_above_reference_percent": 25.0,
            "stddvars_above_threshold_percent": 18.0,
        },
        anomaly_flags={},
        expected=Verdict.FAIL,
        reason_fragment="concordant extreme motion",
    ),
    case(
        "DVARS extreme with normal FD reviews for non-motion artifacts",
        metrics={
            **CLEAN_METRICS,
            "stddvars_above_threshold_percent": 18.0,
        },
        anomaly_flags={},
        expected=Verdict.REVIEW,
        reason_fragment="non-motion",
    ),
    case(
        "FD extreme alone does not fail",
        metrics={
            **CLEAN_METRICS,
            "mean_fd_mm": 0.7,
            "fd_above_reference_percent": 25.0,
        },
        anomaly_flags={},
        expected=Verdict.REVIEW,
    ),
    case(
        "missing metric fails",
        metrics={"mean_fd_mm": None, "fd_above_reference_percent": 1.0,
                 "stddvars_above_threshold_percent": 0.9},
        anomaly_flags={},
        expected=Verdict.FAIL,
        reason_fragment="missing or non-finite",
    ),
    case(
        "session outlier reviews",
        metrics=CLEAN_METRICS,
        anomaly_flags={"mean_fd_mm": True},
        expected=Verdict.REVIEW,
        reason_fragment="relative outlier",
    ),
    case(
        "high-confidence visual FAIL escalates to FAIL",
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[VisualFinding(
            checkpoint="bold_to_t1",
            verdict=CheckpointVerdict.FAIL,
            confidence=0.9,
            reason="clear misalignment",
        )],
        expected=Verdict.FAIL,
        reason_fragment="bold_to_t1",
    ),
    case(
        "low-confidence visual FAIL stays REVIEW",
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[VisualFinding(
            checkpoint="bold_to_t1",
            verdict=CheckpointVerdict.FAIL,
            confidence=0.5,
            reason="uncertain",
        )],
        expected=Verdict.REVIEW,
        reason_fragment="low confidence",
    ),
    case(
        "visual REVIEW reviews",
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[VisualFinding(
            checkpoint="t1_extraction",
            verdict=CheckpointVerdict.REVIEW,
            confidence=0.76,
            reason="possible residue",
        )],
        expected=Verdict.REVIEW,
        reason_fragment="t1_extraction",
    ),
    case(
        "judge ERROR reviews instead of passing silently",
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[VisualFinding(
            checkpoint="t1_extraction",
            verdict=CheckpointVerdict.ERROR,
        )],
        expected=Verdict.REVIEW,
        reason_fragment="judge error",
    ),
]


@pytest.mark.parametrize("name,kwargs", CASES, ids=[name for name, _ in CASES])
def test_decision_table(name, kwargs):
    expected = kwargs.pop("expected")
    reason_fragment = kwargs.pop("reason_fragment", None)
    kwargs.setdefault("visual_findings", [])
    if "visual" not in kwargs:
        kwargs.setdefault("visual_requested", False)
    verdict, reasons = decide_verdict(**kwargs)
    assert verdict is expected, f"reasons: {reasons}"
    if reason_fragment:
        assert any(reason_fragment in reason for reason in reasons)


def test_visual_requested_but_missing_reviews():
    verdict, reasons = decide_verdict(
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[],
        visual_requested=True,
    )
    assert verdict is Verdict.REVIEW
    assert any("no findings" in reason for reason in reasons)


def test_skip_visual_does_not_penalize_missing_findings():
    verdict, _ = decide_verdict(
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[],
        visual_requested=False,
    )
    assert verdict is Verdict.PASS


def test_not_available_image_reviews():
    verdict, reasons = decide_verdict(
        metrics=CLEAN_METRICS,
        anomaly_flags={},
        visual_findings=[
            VisualFinding(
                checkpoint="t1_extraction",
                verdict=CheckpointVerdict.NOT_AVAILABLE,
            )
        ],
    )
    assert verdict is Verdict.REVIEW
    assert any("unavailable" in reason for reason in reasons)


def _record(**overrides):
    base = dict(
        subject="sub-01",
        session="ses-01",
        run="01",
        metrics=dict(CLEAN_METRICS),
        anomaly={"flags": {}},
        visual=[],
        verdict=Verdict.PASS,
        reasons=[],
        thresholds={"mean_fd_mm": 0.3},
        provenance={"git_commit": "abc"},
    )
    base.update(overrides)
    return QCRecord(**base)


def test_qcrecord_json_round_trip(tmp_path):
    record = _record(
        visual=[
            VisualFinding(
                checkpoint="bold_to_t1",
                verdict=CheckpointVerdict.REVIEW,
                confidence=0.76,
                reason="possible inferior temporal misalignment",
                model="qwen3.8-27b",
                images=["run-01-bold-to-t1-fixed.png"],
            )
        ],
        verdict=Verdict.REVIEW,
        reasons=["visual[bold_to_t1] REVIEW: possible inferior temporal misalignment"],
    )
    path = tmp_path / "qc_judge" / "run-01.json"
    record.save(path)
    loaded = QCRecord.load(path)
    assert loaded == record
    payload = json.loads(path.read_text())
    assert payload["schema_version"] == 2
    assert payload["verdict"] == "REVIEW"


def test_save_is_atomic_and_preserves_human_labels_on_rewrite(tmp_path):
    path = tmp_path / "qc_judge" / "run-01.json"
    record = _record()
    record.save(path)
    first = QCRecord.load(path)
    first.human_label = "pass"
    first.human_reviewer = "expert_a"
    first.save(path)
    reloaded = QCRecord.load(path)
    assert reloaded.human_label == "pass"
    assert reloaded.human_reviewer == "expert_a"


def test_schema_one_records_remain_readable():
    payload = _record(visual=[VisualFinding(checkpoint="bold_to_t1",
                                           verdict=CheckpointVerdict.PASS)]).to_dict()
    payload["schema_version"] = 1
    payload["visual"][0].pop("provenance")
    loaded = QCRecord.from_dict(payload)
    assert loaded.visual[0].provenance == {}
    assert loaded.verdict.value == payload["verdict"]
