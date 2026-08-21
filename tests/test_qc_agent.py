"""Tests for the visual QC agent (no network: _chat is stubbed)."""

import json
import socket
from pathlib import Path

import pytest

from fmri_pipeline.agents import qc_agent as qc_agent_module
from fmri_pipeline.agents import qc_prompt
from fmri_pipeline.agents.qc_agent import (
    QwenVisualAgent,
    build_visual_agent_from_config,
)
from fmri_pipeline.qc.decision import CheckpointVerdict


def _make_reportlets(tmp_path: Path, run: str = "01") -> Path:
    reportlet_dir = tmp_path / "reportlets" / "sub-01" / "ses-01"
    reportlet_dir.mkdir(parents=True)
    # Minimal valid PNG (1x1 pixel).
    png = bytes.fromhex(
        "89504e470d0a1a0a0000000d494844520000000100000001080600000"
        "01f15c4890000000d49444154789c6260000000060005"
        "27de3bbb0000000049454e44ae426082"
    )
    (reportlet_dir / "anat-brain-extraction.png").write_bytes(png)
    for name in (
        f"run-{run}-bold-to-t1-fixed.png",
        f"run-{run}-bold-to-t1-moving.png",
    ):
        (reportlet_dir / name).write_bytes(png)
    return reportlet_dir


def _context(tmp_path, run="01"):
    return {
        "subject": "sub-01",
        "session": "ses-01",
        "run": run,
        "qc_dir": tmp_path,
        "metrics": {"mean_fd_mm": 0.08},
        "reportlet_dir": tmp_path / "reportlets" / "sub-01" / "ses-01",
    }


def test_parse_judge_response_accepts_clean_json():
    payload = qc_prompt.parse_judge_response(
        '{"verdict": "REVIEW", "confidence": 0.76, '
        '"reason": "possible misalignment"}',
        "bold_to_t1",
    )
    assert payload["verdict"] == "REVIEW"
    assert payload["confidence"] == 0.76


def test_parse_judge_response_strips_markdown_fence():
    text = '```json\n{"verdict": "PASS", "confidence": 0.9, "reason": "clean"}\n```'
    assert qc_prompt.parse_judge_response(text, "t1_extraction")["verdict"] == "PASS"


@pytest.mark.parametrize(
    "text",
    [
        "not json at all",
        '{"verdict": "MAYBE", "confidence": 0.5}',
        '{"verdict": "PASS", "confidence": 1.7}',
        '{"verdict": "PASS", "confidence": "high"}',
        '{"confidence": 0.5}',
    ],
)
def test_parse_judge_response_rejects_invalid(text):
    with pytest.raises(ValueError):
        qc_prompt.parse_judge_response(text, "t1_extraction")


def test_agent_returns_findings_for_all_checkpoints(tmp_path):
    _make_reportlets(tmp_path)

    responses = {
        "t1_extraction": {
            "verdict": "PASS",
            "confidence": 0.85,
            "reason": "clean extraction",
        },
        "bold_to_t1": {
            "verdict": "REVIEW",
            "confidence": 0.76,
            "reason": "possible inferior temporal misalignment",
        },
    }

    class StubAgent(QwenVisualAgent):
        def _chat(self, messages):
            user_content = messages[1]["content"]
            text = user_content[0]["text"]
            if "brain extraction" in text:
                checkpoint = "t1_extraction"
            else:
                checkpoint = "bold_to_t1"
            return json.dumps(responses[checkpoint])

    agent = StubAgent(api_key=None)
    findings = {item.checkpoint: item for item in agent(_context(tmp_path))}
    assert set(findings) == {"t1_extraction", "bold_to_t1"}
    assert (
        findings["t1_extraction"].verdict is CheckpointVerdict.PASS
    )
    assert findings["bold_to_t1"].verdict is CheckpointVerdict.REVIEW
    assert findings["bold_to_t1"].confidence == 0.76
    assert findings["bold_to_t1"].model == QwenVisualAgent().model_name


def test_agent_reports_missing_images_as_not_available(tmp_path):
    agent = QwenVisualAgent(api_key=None)
    context = _context(tmp_path)  # no reportlets created
    findings = agent(context)
    assert findings
    for finding in findings:
        assert finding.verdict is CheckpointVerdict.NOT_AVAILABLE


def test_agent_degrades_read_timeout_to_error_finding(tmp_path, monkeypatch):
    """A read timeout must become an ERROR finding, not crash judging."""

    _make_reportlets(tmp_path)

    def timed_out(request, timeout):
        raise socket.timeout("timed out")

    monkeypatch.setattr(qc_agent_module.urllib.request, "urlopen", timed_out)
    agent = QwenVisualAgent(api_key=None, max_retries=0)
    findings = agent(_context(tmp_path))
    assert len(findings) == 2
    for finding in findings:
        assert finding.verdict is CheckpointVerdict.ERROR
        assert "judge failed after 1 attempts" in (finding.reason or "")
        assert "timed out" in (finding.reason or "")


def test_agent_concurrency_preserves_order_and_results(tmp_path):
    _make_reportlets(tmp_path)
    responses = {
        "t1_extraction": {
            "verdict": "PASS",
            "confidence": 0.85,
            "reason": "clean extraction",
        },
        "bold_to_t1": {
            "verdict": "REVIEW",
            "confidence": 0.76,
            "reason": "possible misalignment",
        },
    }

    class StubAgent(QwenVisualAgent):
        def _chat(self, messages):
            text = messages[1]["content"][0]["text"]
            checkpoint = (
                "t1_extraction" if "brain extraction" in text else "bold_to_t1"
            )
            return json.dumps(responses[checkpoint])

    serial = StubAgent(api_key=None)
    parallel = StubAgent(api_key=None, concurrency=4)

    serial_findings = serial(_context(tmp_path))
    parallel_findings = parallel(_context(tmp_path))
    assert [item.checkpoint for item in parallel_findings] == [
        item.checkpoint for item in serial_findings
    ]
    for left, right in zip(parallel_findings, serial_findings):
        assert left.to_dict() == right.to_dict()


def test_agent_retries_then_errors_on_garbage(tmp_path):
    _make_reportlets(tmp_path)
    calls = {"count": 0}

    class GarbageAgent(QwenVisualAgent):
        def _chat(self, messages):
            calls["count"] += 1
            return "I think this looks fine but here is no json"

    agent = GarbageAgent(api_key=None, max_retries=2)
    findings = agent(_context(tmp_path))
    # two checkpoints, each retried max_retries+1 times
    assert calls["count"] == 2 * 3
    for finding in findings:
        assert finding.verdict is CheckpointVerdict.ERROR
        assert "judge failed" in (finding.reason or "")


def test_session_level_checkpoint_judged_once(tmp_path):
    reportlet_dir = _make_reportlets(tmp_path)
    # bold-to-t1 images are run-specific: create one pair per run.
    png = (reportlet_dir / "anat-brain-extraction.png").read_bytes()
    for run in ("01", "02", "03"):
        for kind in ("fixed", "moving"):
            (reportlet_dir / f"run-{run}-bold-to-t1-{kind}.png").write_bytes(png)
    judged = []

    class CountingAgent(QwenVisualAgent):
        def _chat(self, messages):
            text = messages[1]["content"][0]["text"]
            if "brain extraction" in text:
                judged.append("t1_extraction")
                return json.dumps(
                    {"verdict": "REVIEW", "confidence": 0.8,
                     "reason": "residue"}
                )
            judged.append("bold_to_t1")
            return json.dumps(
                {"verdict": "PASS", "confidence": 0.9, "reason": "aligned"}
            )

    agent = CountingAgent(api_key=None)
    for run in ("01", "02", "03"):
        context = _context(tmp_path, run=run)
        findings = {item.checkpoint: item for item in agent(context)}
        assert findings["t1_extraction"].checkpoint == "t1_extraction"
    # t1_extraction images are identical across runs: judged exactly once.
    assert judged.count("t1_extraction") == 1
    assert judged.count("bold_to_t1") == 3
    # Cached copies must be independent objects.
    first = agent._cached_finding(
        "t1_extraction", [reportlet_dir / "anat-brain-extraction.png"]
    )
    second = agent._cached_finding(
        "t1_extraction", [reportlet_dir / "anat-brain-extraction.png"]
    )
    assert first is not second and first == second


def test_build_messages_includes_images_and_metrics(tmp_path):
    reportlet_dir = _make_reportlets(tmp_path)
    image_paths = qc_prompt.resolve_checkpoint_images(
        "bold_to_t1", reportlet_dir, "01"
    )
    assert len(image_paths) == 2
    messages = qc_prompt.build_messages(
        "bold_to_t1",
        subject="sub-01",
        session="ses-01",
        run="01",
        metrics={"mean_fd_mm": 0.08},
        image_paths=image_paths,
    )
    assert messages[0]["role"] == "system"
    content = messages[1]["content"]
    assert content[0]["type"] == "text"
    assert "mean_fd_mm" in content[0]["text"]
    image_parts = [part for part in content if part["type"] == "image_url"]
    assert len(image_parts) == 2
    assert image_parts[0]["image_url"]["url"].startswith("data:image/png;base64,")


def test_factory_reads_api_key_file(tmp_path):
    key_file = tmp_path / "vllm.key"
    key_file.write_text("secret-key\n")
    config = {
        "enabled": True,
        "base_url": "http://127.0.0.1:9999/v1",
        "model": "qwen3.8-27b",
        "api_key_file": str(key_file),
        "checkpoints": ["bold_to_t1"],
        "concurrency": 3,
    }
    agent = build_visual_agent_from_config(config)
    assert agent.api_key == "secret-key"
    assert agent.base_url == "http://127.0.0.1:9999/v1"
    assert agent.checkpoints == ["bold_to_t1"]
    assert agent.concurrency == 3
