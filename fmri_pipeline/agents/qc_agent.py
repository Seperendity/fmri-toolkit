"""Visual QC agent backed by interchangeable vision-model providers.

The agent renders no images and makes no preprocessing decisions: it reads
existing QC reportlet PNGs, asks a vision-language model to judge them
against fixed rubrics, and returns :class:`VisualFinding` entries for the
decision engine. Failed or unparseable judge responses become
``CheckpointVerdict.ERROR`` findings, which the decision engine routes to
human review instead of silently passing.

Supported providers (``qc_judge.visual.provider``):

- ``vllm``     local/self-hosted OpenAI-compatible endpoint (default);
               any OpenAI-compatible server works via ``base_url``.
- ``deepseek`` DeepSeek hosted API; requires the exact vision model
               ``deepseek-v4-flash-vision-exp`` (experimental upstream).
- ``codex``    shells out to a locally installed, logged-in ``codex`` CLI
               so ChatGPT/Codex subscription auth can be used instead of
               an API key.
"""

from __future__ import annotations

import json
import os
import subprocess
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Dict, Iterator, List, Mapping, Optional

from ..qc.decision import CheckpointVerdict, VisualFinding
from ..qc.evidence import file_digest, fingerprint, image_problem
from . import qc_prompt


DEFAULT_PROVIDER = "vllm"

DEFAULT_BASE_URL = "http://127.0.0.1:8000/v1"
DEFAULT_MODEL = "qwen3.8-27b"
DEFAULT_API_KEY_FILE = "/root/.codex/vllm-api-key"
DEFAULT_TIMEOUT_SECONDS = 180.0
DEFAULT_MAX_RETRIES = 2
DEFAULT_SEED = 0

DEEPSEEK_BASE_URL = "https://api.deepseek.com"
DEEPSEEK_VISION_MODEL = "deepseek-v4-flash-vision-exp"
DEEPSEEK_API_KEY_ENV = "DEEPSEEK_API_KEY"

CODEX_BINARY = "codex"
CODEX_DEFAULT_MODEL_NAME = "codex-exec-default"

# Per-provider fallbacks used when the config mapping omits the fields.
# ``codex`` delegates model choice to the CLI login/profile by default.
PROVIDER_DEFAULTS: Dict[str, Dict[str, Optional[str]]] = {
    "vllm": {"base_url": DEFAULT_BASE_URL, "model": DEFAULT_MODEL},
    "deepseek": {"base_url": DEEPSEEK_BASE_URL, "model": DEEPSEEK_VISION_MODEL},
    "codex": {"base_url": None, "model": None},
}
PROVIDER_API_KEY_ENV: Dict[str, Optional[str]] = {
    "vllm": None,
    "deepseek": DEEPSEEK_API_KEY_ENV,
    "codex": None,
}

# Checkpoints whose images do not depend on the run label: judged once per
# session and reused for every run of that session.
SESSION_LEVEL_CHECKPOINTS = {"t1_extraction"}


class QwenVisualAgent:
    """Judge QC reportlets with a configurable vision-model backend."""

    def __init__(
        self,
        *,
        provider: str = DEFAULT_PROVIDER,
        base_url: Optional[str] = None,
        model: Optional[str] = None,
        api_key: Optional[str] = None,
        timeout_seconds: float = DEFAULT_TIMEOUT_SECONDS,
        max_retries: int = DEFAULT_MAX_RETRIES,
        checkpoints: Optional[List[str]] = None,
        seed: int = DEFAULT_SEED,
        concurrency: int = 1,
        registration_view: str = "mosaic",
        enable_thinking: bool = False,
        max_tokens: int = 512,
    ) -> None:
        provider = str(provider).strip().lower()
        if provider not in PROVIDER_DEFAULTS:
            raise ValueError(
                f"unknown visual QC provider {provider!r}; expected one of "
                f"{', '.join(sorted(PROVIDER_DEFAULTS))}"
            )
        defaults = PROVIDER_DEFAULTS[provider]
        if registration_view not in ("mosaic", "paired"):
            raise ValueError("registration_view must be mosaic or paired")
        if not isinstance(enable_thinking, bool):
            raise ValueError("enable_thinking must be a boolean")
        if not isinstance(max_tokens, int) or isinstance(max_tokens, bool) or max_tokens < 1:
            raise ValueError("max_tokens must be a positive integer")
        if enable_thinking and provider != "vllm":
            raise ValueError("enable_thinking is supported only by the vllm provider")
        self.registration_view = registration_view
        self.enable_thinking = enable_thinking
        self.max_tokens = max_tokens
        self.provider = provider
        self.base_url = (
            str(base_url if base_url else defaults["base_url"] or "").rstrip("/")
            or None
        )
        model_name = str(model) if model else defaults["model"]
        if provider == "codex" and not model_name:
            model_name = CODEX_DEFAULT_MODEL_NAME
        self.model_name = model_name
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
            image_paths = qc_prompt.required_checkpoint_images(
                checkpoint, reportlet_dir, run, self.registration_view
            )
            problems = [(path.name, image_problem(path)) for path in image_paths]
            problems = [(name, problem) for name, problem in problems if problem]
            if problems:
                return VisualFinding(
                    checkpoint=checkpoint,
                    verdict=CheckpointVerdict.NOT_AVAILABLE,
                    reason="required QC evidence unavailable: " + "; ".join(
                        f"{name}: {problem}" for name, problem in problems
                    ),
                    model=self.model_name,
                    images=[path.name for path in image_paths],
                    provenance={"attempted_calls": 0, "cache_hit": False},
                )
            if checkpoint in SESSION_LEVEL_CHECKPOINTS and not context.get("force"):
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

    def cache_identity(self) -> Dict[str, Any]:
        """Effective inference settings, without credentials or URL secrets."""
        return {
            "agent": f"{type(self).__module__}.{type(self).__qualname__}",
            "provider": self.provider, "model": self.model_name,
            "endpoint_sha256": fingerprint(self.base_url), "seed": self.seed,
            "temperature": 0.0, "max_tokens": self.max_tokens,
            "registration_view": self.registration_view,
            "timeout_seconds": self.timeout_seconds, "max_retries": self.max_retries,
            "checkpoints": list(self.checkpoints),
            "enable_thinking": self.enable_thinking if self.provider == "vllm" else None,
        }

    def _images_key(self, checkpoint: str, image_paths: List[Path]) -> str:
        # Only run-independent anatomical prompts enter this cache.
        prompt = qc_prompt.build_flat_prompt(
            checkpoint, subject="", session="", run="", metrics={},
            registration_view=self.registration_view
        )
        return fingerprint({"checkpoint": checkpoint, "prompt": prompt,
                            "agent": self.cache_identity(),
                            "images": [file_digest(path) for path in image_paths]})

    def _cached_finding(
        self, checkpoint: str, image_paths: List[Path]
    ) -> Optional[VisualFinding]:
        finding = self._session_cache.get(
            self._images_key(checkpoint, image_paths)
        )
        if finding is None:
            return None
        # Independent copy; cached reuse does not count as another model call.
        result = VisualFinding.from_dict(finding.to_dict())
        result.provenance.update(cache_hit=True, attempted_calls=0, elapsed_seconds=0.0)
        return result

    def _store_in_cache(
        self,
        checkpoint: str,
        image_paths: List[Path],
        finding: VisualFinding,
    ) -> None:
        if finding.verdict not in (CheckpointVerdict.ERROR, CheckpointVerdict.NOT_AVAILABLE):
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
        if self.provider == "codex":
            prompt = qc_prompt.build_flat_prompt(
                checkpoint,
                subject=subject,
                session=session,
                run=run,
                metrics=dict(metrics),
                registration_view=self.registration_view,
            )
            messages = None
        else:
            prompt = None
            messages = qc_prompt.build_messages(
                checkpoint,
                subject=subject,
                session=session,
                run=run,
                metrics=dict(metrics),
                registration_view=self.registration_view,
                image_paths=image_paths,
            )
        request_prompt = qc_prompt.build_flat_prompt(
            checkpoint, subject=subject, session=session, run=run, metrics=dict(metrics),
            registration_view=self.registration_view
        )
        request_id = fingerprint({"prompt": request_prompt, "agent": self.cache_identity(),
                                  "images": [file_digest(path) for path in image_paths]})
        started = time.monotonic()
        last_error: Optional[str] = None
        for attempt in range(self.max_retries + 1):
            try:
                if self.provider == "codex":
                    text = self._chat_codex(prompt, image_paths)
                else:
                    text = self._chat(messages)
                payload = qc_prompt.parse_judge_response(text, checkpoint)
                return VisualFinding(
                    checkpoint=checkpoint,
                    verdict=CheckpointVerdict(payload["verdict"]),
                    confidence=payload["confidence"],
                    reason=payload.get("reason"),
                    model=self.model_name,
                    images=[path.name for path in image_paths],
                    provenance={"request_id": request_id, "prompt": request_prompt,
                                "settings": self.cache_identity(), "cache_hit": False,
                                "attempted_calls": attempt + 1,
                                "elapsed_seconds": time.monotonic() - started},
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
            provenance={"request_id": request_id, "prompt": request_prompt,
                        "settings": self.cache_identity(), "cache_hit": False,
                        "attempted_calls": self.max_retries + 1,
                        "elapsed_seconds": time.monotonic() - started},
        )

    def _chat(self, messages: List[Dict[str, Any]]) -> str:
        payload: Dict[str, Any] = {
            "model": self.model_name,
            "messages": messages,
            "temperature": 0.0,
            "max_tokens": self.max_tokens,
            "seed": self.seed,
        }
        if self.provider == "vllm":
            # vLLM-specific extension; hosted APIs reject unknown fields.
            payload["chat_template_kwargs"] = {"enable_thinking": self.enable_thinking}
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
            raise RuntimeError(f"{self.provider} HTTP {error.code}: {detail}") from error
        except urllib.error.URLError as error:
            raise RuntimeError(f"{self.provider} unreachable: {error.reason}") from error
        except OSError as error:
            # Read timeouts surface as socket.timeout, which is an OSError
            # but not a URLError (on Python < 3.10); letting it escape would
            # crash the whole judging session instead of degrading this
            # checkpoint to an ERROR finding for human review.
            raise RuntimeError(f"{self.provider} connection failed: {error}") from error
        try:
            choice = body["choices"][0]
            if choice.get("finish_reason") == "length":
                raise RuntimeError(f"{self.provider} response truncated at the output token limit")
            message = choice["message"]
        except (KeyError, IndexError, TypeError) as error:
            raise RuntimeError(f"unexpected {self.provider} response shape") from error
        content = message.get("content")
        if not isinstance(content, str) or not content.strip():
            raise RuntimeError(f"{self.provider} returned empty content")
        return content

    # -- codex CLI transport ----------------------------------------------

    def _chat_codex(self, prompt: str, image_paths: List[Path]) -> str:
        """Judge one checkpoint through a logged-in ``codex`` CLI.

        The rubric prompt goes over stdin (omitting the positional argument
        makes ``codex exec`` read stdin), which sidesteps the known upstream
        bug where a greedy ``--image`` flag swallows a positional prompt.
        """

        command = [CODEX_BINARY, "exec", "--json", "--skip-git-repo-check"]
        if self.model_name and self.model_name != CODEX_DEFAULT_MODEL_NAME:
            command.extend(["--model", self.model_name])
        for path in image_paths:
            command.extend(["--image", str(path)])
        try:
            completed = subprocess.run(
                command,
                input=prompt,
                capture_output=True,
                text=True,
                timeout=self.timeout_seconds,
                check=False,
            )
        except FileNotFoundError as error:
            raise RuntimeError(
                "codex CLI not found on PATH; install it and run "
                "'codex login', or pick another qc_judge.visual.provider"
            ) from error
        except subprocess.TimeoutExpired as error:
            raise RuntimeError(
                f"codex exec timed out after {self.timeout_seconds:.0f}s"
            ) from error
        if completed.returncode != 0:
            tail = (completed.stderr or completed.stdout or "").strip()[-200:]
            raise RuntimeError(f"codex exec failed ({completed.returncode}): {tail}")
        return _extract_codex_agent_text(completed.stdout)


def _extract_codex_agent_text(stdout: str) -> str:
    """Return the final agent message from ``codex exec --json`` NDJSON."""

    texts: List[str] = []
    for line in stdout.splitlines():
        stripped = line.strip()
        if not stripped.startswith("{"):
            continue
        try:
            event = json.loads(stripped)
        except json.JSONDecodeError:
            continue
        texts.extend(_iter_agent_texts(event))
    for text in reversed(texts):
        if text.strip():
            return text
    raise RuntimeError(
        "could not find an agent message in codex exec output; "
        f"tail: {stdout.strip()[-160:]!r}"
    )


def _iter_agent_texts(node: Any) -> Iterator[str]:
    """Yield agent-message texts from any codex JSON event schema.

    Tolerates both the current ``{"type": "item.completed", "item":
    {"type": "agent_message", "text": ...}}`` events and older payloads
    that nest the message under other keys.
    """

    if isinstance(node, dict):
        if node.get("type") == "agent_message":
            text = node.get("text") or node.get("message")
            if isinstance(text, str):
                yield text
        for value in node.values():
            yield from _iter_agent_texts(value)
    elif isinstance(node, list):
        for item in node:
            yield from _iter_agent_texts(item)


def build_visual_agent_from_config(visual_config: Mapping[str, Any]) -> QwenVisualAgent:
    """Create an agent from the ``qc_judge.visual`` config mapping."""

    provider = str(
        visual_config.get("provider", DEFAULT_PROVIDER)
    ).strip().lower()

    api_key_file = visual_config.get(
        "api_key_file", DEFAULT_API_KEY_FILE if provider == "vllm" else None
    )
    api_key = None
    if api_key_file:
        candidate = Path(str(api_key_file)).expanduser()
        if candidate.exists():
            api_key = candidate.read_text(encoding="utf-8").strip() or None
    if api_key is None and provider != "codex":
        env_name = visual_config.get("api_key_env") or PROVIDER_API_KEY_ENV.get(
            provider
        )
        if env_name:
            api_key = os.environ.get(str(env_name)) or None

    checkpoints = visual_config.get("checkpoints")
    return QwenVisualAgent(
        provider=provider,
        base_url=visual_config.get("base_url"),
        model=visual_config.get("model"),
        api_key=api_key,
        timeout_seconds=float(
            visual_config.get("timeout_seconds", DEFAULT_TIMEOUT_SECONDS)
        ),
        max_retries=int(visual_config.get("max_retries", DEFAULT_MAX_RETRIES)),
        checkpoints=list(checkpoints) if checkpoints else None,
        seed=int(visual_config.get("seed", DEFAULT_SEED)),
        concurrency=int(visual_config.get("concurrency", 1)),
        registration_view=visual_config.get("registration_view", "mosaic"),
        enable_thinking=visual_config.get("enable_thinking", False),
        max_tokens=visual_config.get("max_tokens", 512),
    )
