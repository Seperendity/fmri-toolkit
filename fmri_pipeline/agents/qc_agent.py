"""Visual QC agent backed by a local vLLM (OpenAI-compatible) endpoint.

The agent renders no images and makes no preprocessing decisions: it reads
existing QC reportlet PNGs, asks the vision-language model to judge them
against fixed rubrics, and returns :class:`VisualFinding` entries for the
decision engine. Failed or unparseable judge responses become
``CheckpointVerdict.ERROR`` findings, which the decision engine routes to
human review instead of silently passing.
"""

from __future__ import annotations

import json
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional

from ..qc.decision import CheckpointVerdict, VisualFinding
from . import qc_prompt


DEFAULT_BASE_URL = "http://127.0.0.1:8000/v1"
DEFAULT_MODEL = "qwen3.8-27b"
DEFAULT_API_KEY_FILE = "/root/.codex/vllm-api-key"
DEFAULT_TIMEOUT_SECONDS = 180.0
DEFAULT_MAX_RETRIES = 2
DEFAULT_SEED = 0

# Checkpoints whose images do not depend on the run label: judged once per
# session and reused for every run of that session.
SESSION_LEVEL_CHECKPOINTS = {"t1_extraction"}


class QwenVisualAgent:
    """Judge QC reportlets with a local OpenAI-compatible VLM endpoint."""

    def __init__(
        self,
        *,
        base_url: str = DEFAULT_BASE_URL,
        model: str = DEFAULT_MODEL,
        api_key: Optional[str] = None,
        timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
        max_retries: int = DEFAULT_MAX_RETRIES,
        checkpoints: Optional[List[str]] = None,
        seed: int = DEFAULT_SEED,
        concurrency: int = 1,
    ) -> None:
        self.base_url = base_url.rstrip("/")
        self.model_name = model
        self.api_key = api_key
        self.timeout_seconds = float(timeout_seconds)
        self.max_retries = int(max_retries)
        self.checkpoints = list(checkpoints or qc_prompt.CHECKPOINTS)
        self.seed = seed
        self.concurrency = max(1, int(concurrency))
        # Cache for session-level checkpoints, keyed by checkpoint and the
        # content hash of the judged images.
        self._session_cache: Dict[str, VisualFinding] = {}

    # -- public API -----------------------------------------------------

    def __call__(self, context: Mapping[str, Any]) -> List[VisualFinding]:
        subject = str(context["subject"])
        session = str(context["session"])
        run = str(context["run"])
        reportlet_dir = Path(context["reportlet_dir"])
        metrics = context.get("metrics") or {}

        def evaluate(checkpoint: str) -> VisualFinding:
            image_paths = qc_prompt.resolve_checkpoint_images(
                checkpoint, reportlet_dir, run
            )
            if not image_paths:
                return VisualFinding(
                    checkpoint=checkpoint,
                    verdict=CheckpointVerdict.NOT_AVAILABLE,
                    reason="no QC image found for this checkpoint",
                    model=self.model_name,
                )
            if checkpoint in SESSION_LEVEL_CHECKPOINTS:
                cached = self._cached_finding(checkpoint, image_paths)
                if cached is not None:
                    return cached
            finding = self._judge_checkpoint(
                checkpoint,
                subject=subject,
                session=session,
                run=run,
                metrics=metrics,
                image_paths=image_paths,
            )
            if checkpoint in SESSION_LEVEL_CHECKPOINTS:
                self._store_in_cache(checkpoint, image_paths, finding)
            return finding

        if self.concurrency <= 1 or len(self.checkpoints) <= 1:
            return [evaluate(checkpoint) for checkpoint in self.checkpoints]
        # Findings order must stay aligned with self.checkpoints regardless
        # of concurrency; ThreadPoolExecutor.map preserves input order.
        with ThreadPoolExecutor(max_workers=self.concurrency) as pool:
            return list(pool.map(evaluate, self.checkpoints))

    # -- internals ------------------------------------------------------

    @staticmethod
    def _images_key(checkpoint: str, image_paths: List[Path]) -> str:
        import hashlib

        digest = hashlib.sha256()
        digest.update(checkpoint.encode("utf-8"))
        for path in sorted(image_paths):
            digest.update(str(path).encode("utf-8"))
            try:
                stat = path.stat()
                digest.update(str(stat.st_mtime_ns).encode("utf-8"))
                digest.update(str(stat.st_size).encode("utf-8"))
            except OSError:
                continue
        return digest.hexdigest()

    def _cached_finding(
        self, checkpoint: str, image_paths: List[Path]
    ) -> Optional[VisualFinding]:
        finding = self._session_cache.get(
            self._images_key(checkpoint, image_paths)
        )
        if finding is None:
            return None
        # Return a copy so per-run records never share mutable state.
        return VisualFinding(
            checkpoint=finding.checkpoint,
            verdict=finding.verdict,
            confidence=finding.confidence,
            reason=finding.reason,
            model=finding.model,
            images=list(finding.images),
        )

    def _store_in_cache(
        self,
        checkpoint: str,
        image_paths: List[Path],
        finding: VisualFinding,
    ) -> None:
        self._session_cache[self._images_key(checkpoint, image_paths)] = finding

    def _judge_checkpoint(
        self,
        checkpoint: str,
        *,
        subject: str,
        session: str,
        run: str,
        metrics: Mapping[str, Any],
        image_paths: List[Path],
    ) -> VisualFinding:
        messages = qc_prompt.build_messages(
            checkpoint,
            subject=subject,
            session=session,
            run=run,
            metrics=dict(metrics),
            image_paths=image_paths,
        )
        last_error: Optional[str] = None
        for attempt in range(self.max_retries + 1):
            try:
                text = self._chat(messages)
                payload = qc_prompt.parse_judge_response(text, checkpoint)
                return VisualFinding(
                    checkpoint=checkpoint,
                    verdict=CheckpointVerdict(payload["verdict"]),
                    confidence=payload["confidence"],
                    reason=payload.get("reason"),
                    model=self.model_name,
                    images=[path.name for path in image_paths],
                )
            except (ValueError, RuntimeError) as error:
                last_error = str(error)
                if attempt < self.max_retries:
                    time.sleep(0.5 * (attempt + 1))
        return VisualFinding(
            checkpoint=checkpoint,
            verdict=CheckpointVerdict.ERROR,
            reason=f"judge failed after {self.max_retries + 1} attempts: {last_error}",
            model=self.model_name,
            images=[path.name for path in image_paths],
        )

    def _chat(self, messages: List[Dict[str, Any]]) -> str:
        payload = {
            "model": self.model_name,
            "messages": messages,
            "temperature": 0.0,
            "max_tokens": 512,
            "seed": self.seed,
            "chat_template_kwargs": {"enable_thinking": False},
        }
        headers = {"Content-Type": "application/json"}
        if self.api_key:
            headers["Authorization"] = f"Bearer {self.api_key}"
        request = urllib.request.Request(
            f"{self.base_url}/chat/completions",
            data=json.dumps(payload).encode("utf-8"),
            headers=headers,
            method="POST",
        )
        try:
            with urllib.request.urlopen(
                request, timeout=self.timeout_seconds
            ) as response:
                body = json.load(response)
        except urllib.error.HTTPError as error:
            detail = error.read().decode("utf-8", errors="replace")[:200]
            raise RuntimeError(f"vLLM HTTP {error.code}: {detail}") from error
        except urllib.error.URLError as error:
            raise RuntimeError(f"vLLM unreachable: {error.reason}") from error
        except OSError as error:
            # Read timeouts surface as socket.timeout, which is an OSError
            # but not a URLError (on Python < 3.10); letting it escape would
            # crash the whole judging session instead of degrading this
            # checkpoint to an ERROR finding for human review.
            raise RuntimeError(f"vLLM connection failed: {error}") from error
        try:
            message = body["choices"][0]["message"]
        except (KeyError, IndexError, TypeError) as error:
            raise RuntimeError("unexpected vLLM response shape") from error
        content = message.get("content")
        if not isinstance(content, str) or not content.strip():
            raise RuntimeError("vLLM returned empty content")
        return content


def build_visual_agent_from_config(visual_config: Mapping[str, Any]) -> QwenVisualAgent:
    """Create an agent from the ``qc_judge.visual`` config mapping."""

    api_key = None
    api_key_file = visual_config.get("api_key_file", DEFAULT_API_KEY_FILE)
    if api_key_file:
        candidate = Path(str(api_key_file)).expanduser()
        if candidate.exists():
            api_key = candidate.read_text(encoding="utf-8").strip() or None
    checkpoints = visual_config.get("checkpoints")
    return QwenVisualAgent(
        base_url=str(visual_config.get("base_url", DEFAULT_BASE_URL)),
        model=str(visual_config.get("model", DEFAULT_MODEL)),
        api_key=api_key,
        timeout_seconds=float(
            visual_config.get("timeout_seconds", DEFAULT_TIMEOUT_SECONDS)
        ),
        max_retries=int(visual_config.get("max_retries", DEFAULT_MAX_RETRIES)),
        checkpoints=list(checkpoints) if checkpoints else None,
        seed=int(visual_config.get("seed", DEFAULT_SEED)),
        concurrency=int(visual_config.get("concurrency", 1)),
    )
