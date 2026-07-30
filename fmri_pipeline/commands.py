"""Structured external command execution with cancellation and telemetry."""

from __future__ import annotations

import json
import os
import signal
import subprocess
import threading
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Optional, Union

from .runtime import (
    CancellationError,
    CancellationToken,
    ResourceManager,
    ResourceRequest,
    TelemetryWriter,
    sample_process_tree,
)


class CommandError(RuntimeError):
    def __init__(self, command: List[str], returncode: int, stderr: str):
        super().__init__(
            f"command failed ({returncode}): {' '.join(command)}\n{stderr[-2000:]}"
        )
        self.command = command
        self.returncode = returncode
        self.stderr = stderr


@dataclass
class CommandResult:
    command: List[str]
    returncode: int
    stdout: str
    stderr: str
    elapsed_seconds: float
    pid: Optional[int] = None
    peak_rss_bytes: int = 0


class _ProcessRegistry:
    def __init__(self) -> None:
        self.lock = threading.Lock()
        self.processes: Dict[int, subprocess.Popen] = {}

    def add(self, process: subprocess.Popen) -> None:
        with self.lock:
            self.processes[process.pid] = process

    def remove(self, process: subprocess.Popen) -> None:
        with self.lock:
            self.processes.pop(process.pid, None)

    def snapshot(self) -> List[subprocess.Popen]:
        with self.lock:
            return list(self.processes.values())


class CommandRunner:
    def __init__(
        self,
        log_path: Union[Path, str],
        env: Optional[Dict[str, str]] = None,
        *,
        cancellation: Optional[CancellationToken] = None,
        resources: Optional[ResourceManager] = None,
        telemetry: Optional[TelemetryWriter] = None,
        context: Optional[Mapping[str, object]] = None,
        sample_interval_seconds: float = 5.0,
        termination_grace_seconds: float = 10.0,
        _registry: Optional[_ProcessRegistry] = None,
    ):
        self.log_path = Path(log_path)
        self.log_path.parent.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ)
        if env:
            self.env.update(env)
        for variable in (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS",
            "ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS",
        ):
            self.env.setdefault(variable, "1")
        self.cancellation = cancellation or CancellationToken()
        self.resources = resources
        self.telemetry = telemetry
        self.context = dict(context or {})
        self.sample_interval_seconds = float(sample_interval_seconds)
        self.termination_grace_seconds = float(termination_grace_seconds)
        if self.sample_interval_seconds <= 0:
            raise ValueError("sample_interval_seconds must be positive")
        if self.termination_grace_seconds < 0:
            raise ValueError("termination_grace_seconds must be non-negative")
        self._registry = _registry or _ProcessRegistry()
        self._log_lock = threading.Lock()

    def child(
        self,
        log_path: Union[Path, str],
        *,
        context: Optional[Mapping[str, object]] = None,
    ) -> "CommandRunner":
        merged_context = {**self.context, **dict(context or {})}
        return CommandRunner(
            log_path,
            env=self.env,
            cancellation=self.cancellation,
            resources=self.resources,
            telemetry=self.telemetry,
            context=merged_context,
            sample_interval_seconds=self.sample_interval_seconds,
            termination_grace_seconds=self.termination_grace_seconds,
            _registry=self._registry,
        )

    @staticmethod
    def _terminate_process(
        process: subprocess.Popen,
        grace_seconds: float,
    ) -> None:
        if process.poll() is not None:
            return
        try:
            os.killpg(process.pid, signal.SIGTERM)
        except ProcessLookupError:
            return
        try:
            process.wait(timeout=grace_seconds)
            return
        except subprocess.TimeoutExpired:
            pass
        try:
            os.killpg(process.pid, signal.SIGKILL)
        except ProcessLookupError:
            return
        try:
            process.wait(timeout=max(1.0, grace_seconds))
        except subprocess.TimeoutExpired:
            pass

    def cancel_all(self, reason: str = "cancelled") -> None:
        self.cancellation.cancel(reason)
        for process in self._registry.snapshot():
            self._terminate_process(process, self.termination_grace_seconds)

    def _emit_sample(
        self,
        process: subprocess.Popen,
        argv: List[str],
        request: ResourceRequest,
        context: Mapping[str, object],
    ) -> int:
        if self.telemetry is None:
            return 0
        sample = sample_process_tree(process.pid)
        self.telemetry.emit(
            {
                **self.context,
                **dict(context),
                "command": Path(argv[0]).name,
                "argv": argv,
                "resource_request": request.as_dict(),
                **sample,
            }
        )
        return int(sample.get("rss_bytes", 0))

    def _write_record(self, record: Mapping[str, object]) -> None:
        with self._log_lock:
            with self.log_path.open("a", encoding="utf-8") as handle:
                handle.write(json.dumps(dict(record), ensure_ascii=False) + "\n")

    def run(
        self,
        command: Iterable[str],
        *,
        cwd: Optional[Union[Path, str]] = None,
        check: bool = True,
        resource_request: Optional[ResourceRequest] = None,
        context: Optional[Mapping[str, object]] = None,
    ) -> CommandResult:
        argv = [str(item) for item in command]
        if not argv:
            raise ValueError("command must not be empty")
        self.cancellation.check()
        request = resource_request or (
            self.resources.command_request(argv)
            if self.resources is not None
            else ResourceRequest()
        )
        command_context = dict(context or {})
        owner = str(
            command_context.get("task_id")
            or self.context.get("task_id")
            or f"command-thread-{threading.get_ident()}"
        )
        lease = (
            self.resources.acquire(
                request,
                owner=f"{owner}:{Path(argv[0]).name}",
                cancellation=self.cancellation,
            )
            if self.resources is not None
            else None
        )

        started = time.monotonic()
        process: Optional[subprocess.Popen] = None
        stdout = ""
        stderr = ""
        peak_rss = 0
        cancelled = False
        try:
            process = subprocess.Popen(
                argv,
                cwd=str(cwd) if cwd else None,
                env=self.env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                start_new_session=True,
            )
            self._registry.add(process)
            peak_rss = max(
                peak_rss,
                self._emit_sample(process, argv, request, command_context),
            )
            next_sample = time.monotonic() + self.sample_interval_seconds
            while True:
                if self.cancellation.cancelled and process.poll() is None:
                    cancelled = True
                    self._terminate_process(
                        process, self.termination_grace_seconds
                    )
                timeout = min(0.25, self.sample_interval_seconds)
                try:
                    stdout, stderr = process.communicate(timeout=timeout)
                    break
                except subprocess.TimeoutExpired:
                    now = time.monotonic()
                    if now >= next_sample:
                        peak_rss = max(
                            peak_rss,
                            self._emit_sample(
                                process, argv, request, command_context
                            ),
                        )
                        next_sample = now + self.sample_interval_seconds
            returncode = int(process.returncode)
        finally:
            elapsed = time.monotonic() - started
            if process is not None:
                self._registry.remove(process)
            if lease is not None:
                lease.release()

        record = {
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "command": argv,
            "cwd": str(cwd) if cwd else None,
            "pid": process.pid if process is not None else None,
            "returncode": returncode,
            "elapsed_seconds": elapsed,
            "stdout": stdout,
            "stderr": stderr,
            "cancelled": cancelled or self.cancellation.cancelled,
            "resource_request": request.as_dict(),
            "context": {**self.context, **command_context},
            "peak_rss_bytes": peak_rss,
        }
        self._write_record(record)
        if cancelled or self.cancellation.cancelled:
            raise CancellationError(self.cancellation.reason or "cancelled")
        if check and returncode != 0:
            raise CommandError(argv, returncode, stderr)
        return CommandResult(
            argv,
            returncode,
            stdout,
            stderr,
            elapsed,
            pid=process.pid if process is not None else None,
            peak_rss_bytes=peak_rss,
        )
