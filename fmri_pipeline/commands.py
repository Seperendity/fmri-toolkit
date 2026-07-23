"""Structured external command execution with durable JSONL logs."""

from __future__ import annotations

import json
import os
import subprocess
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Union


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


class CommandRunner:
    def __init__(
        self, log_path: Union[Path, str], env: Optional[Dict[str, str]] = None
    ):
        self.log_path = Path(log_path)
        self.log_path.parent.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ)
        if env:
            self.env.update(env)

    def run(
        self,
        command: Iterable[str],
        *,
        cwd: Optional[Union[Path, str]] = None,
        check: bool = True,
    ) -> CommandResult:
        argv = [str(item) for item in command]
        started = time.monotonic()
        completed = subprocess.run(
            argv,
            cwd=str(cwd) if cwd else None,
            env=self.env,
            text=True,
            capture_output=True,
            check=False,
        )
        elapsed = time.monotonic() - started
        record = {
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "command": argv,
            "cwd": str(cwd) if cwd else None,
            "returncode": completed.returncode,
            "elapsed_seconds": elapsed,
            "stdout": completed.stdout,
            "stderr": completed.stderr,
        }
        with self.log_path.open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(record, ensure_ascii=False) + "\n")
        if check and completed.returncode != 0:
            raise CommandError(argv, completed.returncode, completed.stderr)
        return CommandResult(
            argv, completed.returncode, completed.stdout, completed.stderr, elapsed,
        )
