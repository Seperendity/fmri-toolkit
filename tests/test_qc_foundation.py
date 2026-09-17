"""Regression tests for evidence integrity and unbiased annotation collection."""

import base64
import json
import os
from pathlib import Path

import pytest
import yaml
from PIL import Image

from fmri_pipeline.agents import qc_prompt
from fmri_pipeline.agents.qc_agent import QwenVisualAgent
from fmri_pipeline.cli import main
from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.qc.annotations import (
    append_events, matching_events, read_events, reference_label,
)
from fmri_pipeline.qc.decision import CheckpointVerdict, QCRecord, Verdict
from fmri_pipeline.qc.judge import judge_session
from fmri_pipeline.qc.review import (
    export_annotations_csv, label_run, label_runs, load_records, write_review_html,
)

from test_qc_judge import _seed_dataset, minimal_config


class CountingAgent(QwenVisualAgent):
    def __init__(self):
        super().__init__(checkpoints=["bold_to_t1"], max_retries=0)
        self.calls = 0
        self.fail = False

    def _chat(self, messages):
        self.calls += 1
        if self.fail:
            raise RuntimeError("transient failure")
        return json.dumps({"verdict": "PASS", "confidence": 0.9,
                           "reason": "MODEL_ANSWER_SENTINEL"})


def seed_case(tmp_path, runs=("01", "02")):
    data = _seed_dataset(tmp_path, minimal_config(tmp_path, runs),
                         {run: 0.08 for run in runs})
    directory = Path(data["outputs"]["qc_dir"]) / "reportlets" / "sub-01" / "ses-01"
    directory.mkdir(parents=True)
    for run in runs:
        for suffix in ("fixed", "moving"):
            Image.new("RGB", (8, 8), (20, 30, 40)).save(
                directory / f"run-{run}-bold-to-t1-{suffix}.png", compress_level=0
            )
    return PipelineConfig.from_dict(data), directory


def changed_png_same_stat(path):
    stat = path.stat()
    Image.new("RGB", (8, 8), (100, 30, 40)).save(path, compress_level=0)
    assert path.stat().st_size == stat.st_size
    os.utime(path, ns=(stat.st_atime_ns, stat.st_mtime_ns))


def test_record_cache_tracks_images_prompt_model_and_thresholds(tmp_path, monkeypatch):
    config, images = seed_case(tmp_path)
    agent = CountingAgent()
    first = judge_session(config, visual_agent=agent)
    first_id = first.records[0].provenance["decision_id"]
    again = judge_session(config, visual_agent=agent)
    assert agent.calls == 2
    assert again.records[0].provenance["decision_id"] == first_id
    changed_png_same_stat(images / "run-01-bold-to-t1-fixed.png")
    changed = judge_session(config, visual_agent=agent)
    assert agent.calls == 3
    assert changed.records[0].provenance["decision_id"] != first_id
    before = changed.records[0].provenance["decision_id"]
    monkeypatch.setattr(qc_prompt, "SYSTEM_PROMPT", qc_prompt.SYSTEM_PROMPT + "\nClarify boundaries.")
    changed = judge_session(config, visual_agent=agent)
    assert changed.records[0].provenance["decision_id"] != before
    before = changed.records[0].provenance["decision_id"]
    agent.model_name = "different-model"
    changed = judge_session(config, visual_agent=agent)
    assert changed.records[0].provenance["decision_id"] != before
    changed = judge_session(config, visual_agent=agent, thresholds={"mean_fd_mm": 0.01})
    assert all(record.verdict is Verdict.REVIEW for record in changed.records)
    assert list(changed.output_dir.joinpath("history").glob("*.json"))


def test_cache_tracks_anomaly_reference_and_retries_errors(tmp_path):
    config, _ = seed_case(tmp_path)
    agent = CountingAgent()
    first = judge_session(config, visual_agent=agent)
    report = Path(config.data["outputs"]["qc_dir"]) / "preprocessing_visual_qc.json"
    payload = json.loads(report.read_text())
    payload["runs"]["02"]["motion"]["mean_fd_mm"] = 0.9
    report.write_text(json.dumps(payload))
    changed = judge_session(config, visual_agent=agent)
    assert changed.records[0].provenance["decision_id"] != first.records[0].provenance["decision_id"]
    agent.fail = True
    failed = judge_session(config, visual_agent=agent, force=True)
    assert all(record.visual[0].verdict is CheckpointVerdict.ERROR for record in failed.records)
    agent.fail = False
    recovered = judge_session(config, visual_agent=agent)
    assert all(record.visual[0].verdict is CheckpointVerdict.PASS for record in recovered.records)


def test_partial_and_corrupt_images_never_call_model(tmp_path):
    config, images = seed_case(tmp_path)
    (images / "run-01-bold-to-t1-moving.png").unlink()
    (images / "run-02-bold-to-t1-fixed.png").write_bytes(b"not a PNG")
    agent = CountingAgent()
    result = judge_session(config, visual_agent=agent)
    assert agent.calls == 0
    assert all(record.verdict is Verdict.REVIEW for record in result.records)
    assert all(record.visual[0].verdict is CheckpointVerdict.NOT_AVAILABLE for record in result.records)
    assert all(not record.provenance["evidence"]["bold_to_t1"]["complete"] for record in result.records)


@pytest.mark.parametrize("value", ["NaN", "Infinity", "-Infinity", "true"])
def test_nonfinite_or_boolean_confidence_is_invalid(value):
    with pytest.raises(ValueError):
        qc_prompt.parse_judge_response('{"verdict":"PASS","confidence":' + value + '}', "bold_to_t1")


def test_blind_page_is_frozen_and_contains_no_answers(tmp_path):
    config, images = seed_case(tmp_path)
    result = judge_session(config, visual_agent=CountingAgent())
    first = result.records[0]
    evidence_id = first.provenance["evidence"]["bold_to_t1"]["evidence_id"]
    before = (images / "run-01-bold-to-t1-fixed.png").read_bytes()
    changed_png_same_stat(images / "run-01-bold-to-t1-fixed.png")
    label_run(config, run="01", checkpoint="bold_to_t1", evidence_id=evidence_id,
              label="fail", reviewer="expert", note="EXPERT_NOTE_SENTINEL")
    path = write_review_html(config, blind=True, seed=9)
    page = path.read_text()
    assert "run 01" in page and "run 02" in page
    assert "MODEL_ANSWER_SENTINEL" not in page and "EXPERT_NOTE_SENTINEL" not in page
    assert "confidence" not in page and "verdict-" not in page
    assert base64.b64encode(before).decode() in page
    assert "--evidence-id" in page
    # Changing machine verdicts must not affect order, markup, or counters.
    first.verdict = Verdict.FAIL
    first.save(result.output_dir / "run-01.json")
    assert write_review_html(config, blind=True, seed=9).read_text() == page
    updated = judge_session(config, visual_agent=CountingAgent())
    new_id = updated.records[0].provenance["evidence"]["bold_to_t1"]["evidence_id"]
    assert new_id != evidence_id
    with pytest.raises(ValueError, match="stale evidence"):
        label_run(config, run="01", checkpoint="bold_to_t1", evidence_id=evidence_id,
                  label="pass", reviewer="expert")
    events = matching_events(read_events(result.output_dir), updated.records[0], "bold_to_t1", new_id)
    assert reference_label(events)["basis"] == "unlabeled"


def test_multi_expert_revisions_and_adjudication_are_preserved(tmp_path):
    config, _ = seed_case(tmp_path, runs=("01",))
    result = judge_session(config, visual_agent=CountingAgent())
    eid = result.records[0].provenance["evidence"]["bold_to_t1"]["evidence_id"]
    common = dict(run="01", checkpoint="bold_to_t1", evidence_id=eid)
    label_run(config, label="pass", reviewer="A", **common)
    label_run(config, label="fail", reviewer="B", **common)
    events = read_events(result.output_dir)
    assert len(events) == 2
    assert reference_label(events)["basis"] == "unresolved"
    label_run(config, label="pass", reviewer="C", adjudicate=True,
              based_on=[event["event_id"] for event in events], **common)
    assert reference_label(read_events(result.output_dir))["basis"] == "adjudication"
    label_run(config, label="uncertain", reviewer="B", **common)
    history = read_events(result.output_dir)
    assert len(history) == 4 and history[-1]["supersedes"] == events[1]["event_id"]
    assert reference_label(history)["basis"] == "unresolved"
    assert load_records(config)[0].human_label is None  # checkpoint != run label
    text = export_annotations_csv(config).read_text()
    assert events[0]["event_id"] in text and "adjudication" in text


def test_annotation_batch_rolls_back_all_events(tmp_path):
    good = dict(subject="s", session="ses", run="01", checkpoint="bold_to_t1",
                evidence_id="x", label="pass", reviewer="A")
    bad = dict(good, run="02", label="invalid")
    with pytest.raises(ValueError):
        append_events(tmp_path, [good, bad])
    assert read_events(tmp_path) == []


def test_legacy_label_is_archived_but_not_transferred_to_new_evidence(tmp_path):
    config, images = seed_case(tmp_path, runs=("01",))
    result = judge_session(config, visual_agent=CountingAgent())
    record = result.records[0]
    record.human_label, record.human_reviewer = "pass", "old-expert"
    record.save(result.output_dir / "run-01.json")
    label_run(config, run="01", label="fail", reviewer="new-expert")
    assert len(read_events(result.output_dir)) == 2
    changed_png_same_stat(images / "run-01-bold-to-t1-fixed.png")
    updated = judge_session(config, visual_agent=CountingAgent())
    assert updated.records[0].human_label is None
    assert len(read_events(result.output_dir)) == 2
    assert any(QCRecord.load(path).human_label == "fail"
               for path in result.output_dir.joinpath("history").glob("*.json"))


def test_snapshot_tampering_blocks_review_and_annotation(tmp_path):
    config, _ = seed_case(tmp_path, runs=("01",))
    result = judge_session(config, visual_agent=CountingAgent())
    manifest = result.records[0].provenance["evidence"]["bold_to_t1"]
    path = result.output_dir / manifest["snapshot_dir"] / manifest["images"][0]["name"]
    path.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="modified"):
        write_review_html(config, blind=True)
    with pytest.raises(ValueError, match="modified"):
        label_run(config, run="01", checkpoint="bold_to_t1", evidence_id=manifest["evidence_id"],
                  label="pass", reviewer="A")
    assert read_events(result.output_dir) == []


def test_cli_blind_review_and_event_export(tmp_path, capsys):
    config, _ = seed_case(tmp_path, runs=("01",))
    result = judge_session(config, visual_agent=CountingAgent())
    filename = tmp_path / "pipeline.yaml"
    filename.write_text(yaml.safe_dump(config.data))
    assert main(["qc-review", "--config", str(filename), "--blind"]) == 0
    output = json.loads(capsys.readouterr().out)
    assert output["blind"] and "verdicts" not in output and "csv_export" not in output
    blind_page = Path(output["html_report"]).read_text()
    assert str(filename) in blind_page and "PIPELINE.yaml" not in blind_page
    eid = result.records[0].provenance["evidence"]["bold_to_t1"]["evidence_id"]
    assert main(["qc-label", "--config", str(filename), "--run", "01", "--checkpoint", "bold_to_t1",
                 "--evidence-id", eid, "--label", "pass", "--reviewer", "A", "--blind"]) == 0
    capsys.readouterr()
    assert main(["qc-export", "--config", str(filename), "--format", "annotations"]) == 0
    assert read_events(result.output_dir)[0]["model_visible"] is False


def test_batch_stale_evidence_leaves_all_annotations_unchanged(tmp_path):
    config, images = seed_case(tmp_path)
    changed_png_same_stat(images / "run-02-bold-to-t1-fixed.png")
    result = judge_session(config, visual_agent=CountingAgent())
    eid = result.records[0].provenance["evidence"]["bold_to_t1"]["evidence_id"]
    with pytest.raises(ValueError, match="stale evidence"):
        label_runs(config, runs=["01", "02"], label="pass", reviewer="A",
                   checkpoint="bold_to_t1", evidence_id=eid)
    assert read_events(result.output_dir) == []


def test_sql_failure_rolls_back_inserted_events(tmp_path, monkeypatch):
    import sqlite3
    from types import SimpleNamespace
    from fmri_pipeline.qc import annotations

    monkeypatch.setattr(annotations.uuid, "uuid4", lambda: SimpleNamespace(hex="duplicate"))
    event = dict(subject="s", session="ses", run="01", checkpoint="bold_to_t1",
                 evidence_id="x", label="pass", reviewer="A")
    with pytest.raises(sqlite3.IntegrityError):
        append_events(tmp_path, [event, dict(event, reviewer="B")])
    assert read_events(tmp_path) == []


def test_concurrent_reviewers_do_not_overwrite_opinions(tmp_path):
    from concurrent.futures import ThreadPoolExecutor

    append_events(tmp_path, [])
    event = dict(subject="s", session="ses", run="01", checkpoint="bold_to_t1",
                 evidence_id="x", label="pass")
    with ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(lambda name: append_events(tmp_path, [dict(event, reviewer=name)]),
                                ["A", "B"]))
    assert len(results) == 2
    assert {item["reviewer"] for item in read_events(tmp_path)} == {"A", "B"}


def test_shared_anatomy_cache_is_content_and_prompt_sensitive(tmp_path, monkeypatch):
    from test_qc_agent import _make_reportlets, _context

    images = _make_reportlets(tmp_path)
    agent = CountingAgent()
    agent.checkpoints = ["t1_extraction"]
    first_context = _context(tmp_path)
    agent(first_context)
    second_context = dict(first_context, run="02", metrics={"mean_fd_mm": 9.9})
    agent(second_context)
    assert agent.calls == 1
    prompt = qc_prompt.build_flat_prompt("t1_extraction", subject="s", session="v", run="02",
                                        metrics={"mean_fd_mm": 9.9})
    assert "mean_fd_mm" not in prompt
    Image.new("RGB", (8, 8), (20, 30, 40)).save(images / "anat-brain-extraction.png", compress_level=0)
    agent(second_context)
    changed_png_same_stat(images / "anat-brain-extraction.png")
    agent(second_context)
    assert agent.calls == 3
    monkeypatch.setattr(qc_prompt, "SYSTEM_PROMPT", qc_prompt.SYSTEM_PROMPT + "\nNew rubric.")
    agent(second_context)
    assert agent.calls == 4
    agent(dict(second_context, force=True))
    assert agent.calls == 5


def test_annotation_does_not_invalidate_inference_cache(tmp_path):
    config, _ = seed_case(tmp_path, runs=("01",))
    agent = CountingAgent()
    first = judge_session(config, visual_agent=agent)
    eid = first.records[0].provenance["evidence"]["bold_to_t1"]["evidence_id"]
    label_run(config, run="01", checkpoint="bold_to_t1", evidence_id=eid, label="fail", reviewer="A")
    second = judge_session(config, visual_agent=agent)
    assert agent.calls == 1
    assert second.records[0].provenance["decision_id"] == first.records[0].provenance["decision_id"]
    text = (second.output_dir / second.records[0].provenance["inputs_snapshot"]).read_text()
    assert '"reviewer"' not in text and '"api_key"' not in text


def test_paired_judge_cache_tracks_view_thinking_and_budget(tmp_path):
    config, images = seed_case(tmp_path, runs=("01",))
    agent = CountingAgent()
    baseline = judge_session(config, visual_agent=agent).records[0]
    Image.new("RGB", (8, 8), (20, 30, 40)).save(images / "run-01-bold-to-t1-paired.png", compress_level=0)
    agent.registration_view = "paired"
    paired = judge_session(config, visual_agent=agent).records[0]
    assert agent.calls == 2
    assert paired.provenance["evidence"]["bold_to_t1"]["evidence_id"] != baseline.provenance["evidence"]["bold_to_t1"]["evidence_id"]
    judge_session(config, visual_agent=agent)
    assert agent.calls == 2
    agent.enable_thinking = True
    judge_session(config, visual_agent=agent)
    assert agent.calls == 3
    agent.max_tokens = 8192
    judge_session(config, visual_agent=agent)
    assert agent.calls == 4
    changed_png_same_stat(images / "run-01-bold-to-t1-paired.png")
    judge_session(config, visual_agent=agent)
    assert agent.calls == 5
