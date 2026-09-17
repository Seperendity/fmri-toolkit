"""Tests for the visual QC agent (no network: transports are stubbed)."""

import json
import socket
import subprocess
from pathlib import Path

import pytest

from fmri_pipeline.agents import qc_agent as qc_agent_module
from fmri_pipeline.agents import qc_prompt
from fmri_pipeline.agents.qc_agent import (
    QwenVisualAgent,
    build_visual_agent_from_config,
)
from fmri_pipeline.qc.decision import CheckpointVerdict


class _FakeResponse:
    def __init__(self, body):
        self._body = json.dumps(body).encode("utf-8")

    def read(self):
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False


def _capture_urlopen(monkeypatch, captured, content):
    def fake_urlopen(request, timeout):
        captured["url"] = request.full_url
        captured["payload"] = json.loads(request.data.decode("utf-8"))
        captured["auth"] = request.get_header("Authorization")
        return _FakeResponse(
            {
                "choices": [
                    {"message": {"content": json.dumps(content)}}
                ]
            }
        )

    monkeypatch.setattr(qc_agent_module.urllib.request, "urlopen", fake_urlopen)


def _make_reportlets(tmp_path: Path, run: str = "01") -> Path:
    reportlet_dir = tmp_path / "reportlets" / "sub-01" / "ses-01"
    reportlet_dir.mkdir(parents=True)
    # Minimal valid PNG (1x1 pixel).
    png = bytes.fromhex("89504e470d0a1a0a0000000d49484452000000010000000108060000001f15c4890000000d49444154789c63606060f80f00010401005fe5c34b0000000049454e44ae426082")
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


def test_parse_judge_response_recovers_json_from_prose():
    text = (
        "Here is my assessment of the registration.\n\n"
        '{"verdict": "REVIEW", "confidence": 0.6, '
        '"reason": "temporal lobe coverage"}\n\n'
        "Let me know if you need anything else."
    )
    payload = qc_prompt.parse_judge_response(text, "bold_to_t1")
    assert payload["verdict"] == "REVIEW"
    assert payload["confidence"] == 0.6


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
        left_data, right_data = left.to_dict(), right.to_dict()
        assert left_data["provenance"].pop("elapsed_seconds") >= 0
        assert right_data["provenance"].pop("elapsed_seconds") >= 0
        assert left_data == right_data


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


def test_vllm_provider_keeps_chat_template_extension(tmp_path, monkeypatch):
    _make_reportlets(tmp_path)
    captured = {}
    _capture_urlopen(
        monkeypatch,
        captured,
        {"verdict": "PASS", "confidence": 0.9, "reason": "ok"},
    )
    agent = build_visual_agent_from_config({"enabled": True})
    findings = agent(_context(tmp_path))
    assert agent.provider == "vllm"
    assert captured["payload"]["chat_template_kwargs"] == {
        "enable_thinking": False
    }
    assert all(item.verdict is CheckpointVerdict.PASS for item in findings)


def test_deepseek_provider_uses_vision_model_and_clean_payload(
    tmp_path, monkeypatch
):
    _make_reportlets(tmp_path)
    captured = {}
    _capture_urlopen(
        monkeypatch,
        captured,
        {"verdict": "PASS", "confidence": 0.8, "reason": "clean"},
    )
    monkeypatch.setenv("DEEPSEEK_API_KEY", "ds-secret")
    agent = build_visual_agent_from_config({"provider": "deepseek"})
    findings = agent(_context(tmp_path))
    assert agent.base_url == "https://api.deepseek.com"
    assert agent.model_name == "deepseek-v4-flash-vision-exp"
    assert captured["url"] == "https://api.deepseek.com/chat/completions"
    assert captured["payload"]["model"] == "deepseek-v4-flash-vision-exp"
    assert "chat_template_kwargs" not in captured["payload"]
    assert captured["auth"] == "Bearer ds-secret"
    assert all(item.verdict is CheckpointVerdict.PASS for item in findings)


def test_codex_provider_judges_via_cli(tmp_path, monkeypatch):
    reportlet_dir = _make_reportlets(tmp_path)
    ndjson = "\n".join(
        [
            json.dumps({"type": "turn.started"}),
            json.dumps(
                {
                    "type": "item.completed",
                    "item": {
                        "type": "agent_message",
                        "text": (
                            '```json\n{"verdict": "REVIEW", '
                            '"confidence": 0.7, "reason": "skull residue"}\n```'
                        ),
                    },
                }
            ),
        ]
    )
    calls = {}

    def fake_run(command, **kwargs):
        calls.setdefault("commands", []).append(list(command))
        calls.setdefault("inputs", []).append(kwargs.get("input"))
        return subprocess.CompletedProcess(
            command, 0, stdout=ndjson, stderr=""
        )

    monkeypatch.setattr(qc_agent_module.subprocess, "run", fake_run)
    agent = build_visual_agent_from_config({"provider": "codex"})
    findings = {item.checkpoint: item for item in agent(_context(tmp_path))}
    commands = calls["commands"]
    assert len(commands) == 2
    command = commands[0]
    assert command[:4] == ["codex", "exec", "--json", "--skip-git-repo-check"]
    # No explicit model: the CLI login/profile default is used.
    assert "--model" not in command
    assert str(reportlet_dir / "anat-brain-extraction.png") in command
    # Prompt travels over stdin and carries both system contract and rubric.
    assert "quality-control judge" in calls["inputs"][0]
    assert "brain extraction" in calls["inputs"][0]
    assert "BOLD-to-T1 registration" in calls["inputs"][1]
    assert findings["t1_extraction"].verdict is CheckpointVerdict.REVIEW
    assert findings["t1_extraction"].confidence == 0.7
    assert findings["t1_extraction"].model == "codex-exec-default"


def test_codex_provider_degrades_failure_to_error_finding(tmp_path, monkeypatch):
    _make_reportlets(tmp_path)

    def fake_run(command, **kwargs):
        return subprocess.CompletedProcess(command, 1, stdout="", stderr="boom")

    monkeypatch.setattr(qc_agent_module.subprocess, "run", fake_run)
    agent = QwenVisualAgent(provider="codex", max_retries=0)
    findings = agent(_context(tmp_path))
    assert findings
    for item in findings:
        assert item.verdict is CheckpointVerdict.ERROR
        assert "codex exec failed (1)" in (item.reason or "")


def test_codex_provider_missing_cli_degrades_to_error(tmp_path, monkeypatch):
    _make_reportlets(tmp_path)

    def fake_run(command, **kwargs):
        raise FileNotFoundError("codex")

    monkeypatch.setattr(qc_agent_module.subprocess, "run", fake_run)
    agent = QwenVisualAgent(provider="codex", max_retries=0)
    findings = agent(_context(tmp_path))
    for item in findings:
        assert item.verdict is CheckpointVerdict.ERROR
        assert "codex CLI not found" in (item.reason or "")


def test_codex_agent_text_extraction_tolerates_legacy_schema():
    stdout = "\n".join(
        [
            json.dumps({"type": "session.created"}),
            json.dumps(
                {
                    "msg": {
                        "type": "agent_message",
                        "message": '{"verdict": "FAIL", '
                        '"confidence": 0.95, "reason": "cut cortex"}',
                    }
                }
            ),
        ]
    )
    text = qc_agent_module._extract_codex_agent_text(stdout)
    payload = qc_prompt.parse_judge_response(text, "t1_extraction")
    assert payload["verdict"] == "FAIL"


def test_factory_accepts_provider_casing_and_rejects_unknown():
    agent = build_visual_agent_from_config({"provider": " DeepSeek "})
    assert agent.provider == "deepseek"
    assert agent.model_name == "deepseek-v4-flash-vision-exp"
    with pytest.raises(ValueError):
        build_visual_agent_from_config({"provider": "nope"})
    with pytest.raises(ValueError):
        QwenVisualAgent(provider="nope")


def test_paired_view_requires_its_own_evidence_and_sends_frozen_image(tmp_path, monkeypatch):
    import base64
    from fmri_pipeline.qc.evidence import freeze_evidence, verified_snapshot

    images = _make_reportlets(tmp_path)
    captured = {}
    _capture_urlopen(monkeypatch, captured, {"verdict": "FAIL", "confidence": 0.8, "reason": "offset"})
    agent = build_visual_agent_from_config({
        "checkpoints": ["bold_to_t1"], "registration_view": "paired",
        "enable_thinking": True, "max_tokens": 8192, "max_retries": 0,
    })
    # Old mosaics cannot silently satisfy the new evidence contract.
    assert agent(_context(tmp_path))[0].verdict is CheckpointVerdict.NOT_AVAILABLE
    assert not captured
    paired = images / "run-01-bold-to-t1-paired.png"
    paired.write_bytes((images / "run-01-bold-to-t1-fixed.png").read_bytes())
    evidence, frozen = freeze_evidence(tmp_path / "judge", images, "01", ["bold_to_t1"], registration_view="paired")
    paired.unlink()  # Only the frozen bytes should be needed from here.
    context = {**_context(tmp_path), "reportlet_dir": frozen}
    finding = agent(context)[0]
    assert finding.verdict is CheckpointVerdict.FAIL
    payload = captured["payload"]
    assert payload["chat_template_kwargs"] == {"enable_thinking": True}
    assert payload["max_tokens"] == 8192
    content = payload["messages"][1]["content"]
    assert len(content) == 2 and "mean_fd_mm" not in content[0]["text"]
    assert base64.b64decode(content[1]["image_url"]["url"].split(",")[1]) == verified_snapshot(tmp_path / "judge", evidence["bold_to_t1"])[0].read_bytes()
    assert finding.provenance["settings"]["registration_view"] == "paired"


def test_truncated_response_never_becomes_pass(tmp_path, monkeypatch):
    _make_reportlets(tmp_path)
    def fake_urlopen(request, timeout):
        return _FakeResponse({"choices": [{"finish_reason": "length", "message": {
            "content": '{"verdict":"PASS","confidence":0.9,"reason":"looks good"}'
        }}]})
    monkeypatch.setattr(qc_agent_module.urllib.request, "urlopen", fake_urlopen)
    finding = QwenVisualAgent(checkpoints=["bold_to_t1"], max_retries=0)(_context(tmp_path))[0]
    assert finding.verdict is CheckpointVerdict.ERROR
    assert "truncated" in finding.reason
