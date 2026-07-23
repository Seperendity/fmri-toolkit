"""SQLite-backed pipeline run and task state."""

from __future__ import annotations

import json
import sqlite3
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Union


def _outputs_are_current(outputs_json: str, stats_json: str) -> bool:
    outputs = json.loads(outputs_json or "[]")
    recorded = json.loads(stats_json or "[]")
    if not outputs or len(outputs) != len(recorded):
        return False
    for output, expected in zip(outputs, recorded):
        path = Path(output)
        try:
            stat = path.stat()
        except FileNotFoundError:
            return False
        if (
            expected.get("path") != output
            or expected.get("size") != stat.st_size
            or expected.get("mtime_ns") != stat.st_mtime_ns
        ):
            return False
    return True


def _output_stats(outputs: List[str]) -> List[Dict[str, Any]]:
    result = []
    for output in outputs:
        stat = Path(output).stat()
        result.append(
            {"path": output, "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
        )
    return result


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


class StateStore:
    def __init__(self, path: Union[Path, str]):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.connection = sqlite3.connect(str(self.path))
        self.connection.row_factory = sqlite3.Row
        self._initialize()

    def close(self) -> None:
        self.connection.close()

    def _initialize(self) -> None:
        self.connection.executescript(
            """
            CREATE TABLE IF NOT EXISTS runs (
                run_id TEXT PRIMARY KEY,
                config_path TEXT NOT NULL,
                status TEXT NOT NULL,
                created_at TEXT NOT NULL,
                updated_at TEXT NOT NULL
            );
            CREATE TABLE IF NOT EXISTS tasks (
                run_id TEXT NOT NULL,
                task_id TEXT NOT NULL,
                stage TEXT NOT NULL,
                status TEXT NOT NULL,
                signature TEXT NOT NULL,
                command_json TEXT,
                outputs_json TEXT,
                output_stats_json TEXT,
                error TEXT,
                started_at TEXT,
                finished_at TEXT,
                PRIMARY KEY (run_id, task_id),
                FOREIGN KEY (run_id) REFERENCES runs(run_id)
            );
            """
        )
        columns = {
            row[1]
            for row in self.connection.execute("PRAGMA table_info(tasks)").fetchall()
        }
        if "output_stats_json" not in columns:
            self.connection.execute(
                "ALTER TABLE tasks ADD COLUMN output_stats_json TEXT"
            )
        self.connection.commit()

    def create_run(
        self, config_path: Union[Path, str], run_id: Optional[str] = None
    ) -> str:
        identifier = run_id or uuid.uuid4().hex[:12]
        existing = self.connection.execute(
            "SELECT config_path FROM runs WHERE run_id=?", (identifier,)
        ).fetchone()
        if (
            existing
            and Path(existing["config_path"]).resolve() != Path(config_path).resolve()
        ):
            raise ValueError(
                f"run_id {identifier!r} already belongs to {existing['config_path']}"
            )
        now = _now()
        self.connection.execute(
            "INSERT OR IGNORE INTO runs(run_id, config_path, status, created_at, updated_at) "
            "VALUES (?, ?, 'running', ?, ?)",
            (identifier, str(config_path), now, now),
        )
        self.connection.execute(
            "UPDATE runs SET status='running', updated_at=? WHERE run_id=?",
            (now, identifier),
        )
        self.connection.commit()
        return identifier

    def set_run_status(self, run_id: str, status: str) -> None:
        self.connection.execute(
            "UPDATE runs SET status=?, updated_at=? WHERE run_id=?",
            (status, _now(), run_id),
        )
        self.connection.commit()

    def task_signature(self, run_id: str, task_id: str) -> Optional[str]:
        row = self.connection.execute(
            "SELECT signature FROM tasks WHERE run_id=? AND task_id=?",
            (run_id, task_id),
        ).fetchone()
        return row["signature"] if row else None

    def reusable_task_outputs(
        self, task_id: str, signature: str
    ) -> Optional[List[Path]]:
        rows = self.connection.execute(
            "SELECT outputs_json, output_stats_json FROM tasks "
            "WHERE task_id=? AND signature=? AND status='completed' "
            "ORDER BY finished_at DESC",
            (task_id, signature),
        ).fetchall()
        for row in rows:
            if _outputs_are_current(row["outputs_json"], row["output_stats_json"]):
                return [Path(path) for path in json.loads(row["outputs_json"])]
        return None

    def task_is_reusable(self, run_id: str, task_id: str, signature: str) -> bool:
        row = self.connection.execute(
            "SELECT status, signature, outputs_json, output_stats_json FROM tasks WHERE run_id=? AND task_id=?",
            (run_id, task_id),
        ).fetchone()
        if not row or row["status"] != "completed" or row["signature"] != signature:
            return False
        return _outputs_are_current(row["outputs_json"], row["output_stats_json"])

    def start_task(self, run_id: str, task_id: str, stage: str, signature: str) -> None:
        self.connection.execute(
            """
            INSERT INTO tasks(run_id, task_id, stage, status, signature, started_at)
            VALUES (?, ?, ?, 'running', ?, ?)
            ON CONFLICT(run_id, task_id) DO UPDATE SET
              stage=excluded.stage, status='running', signature=excluded.signature,
              command_json=NULL, outputs_json=NULL, output_stats_json=NULL, error=NULL,
              started_at=excluded.started_at, finished_at=NULL
            """,
            (run_id, task_id, stage, signature, _now()),
        )
        self.connection.commit()

    def finish_task(
        self,
        run_id: str,
        task_id: str,
        outputs: Iterable[Union[Path, str]],
        commands: Optional[Iterable[Iterable[str]]] = None,
    ) -> None:
        output_paths = [str(path) for path in outputs]
        stats = _output_stats(output_paths)
        self.connection.execute(
            "UPDATE tasks SET status='completed', outputs_json=?, output_stats_json=?, command_json=?, "
            "finished_at=? WHERE run_id=? AND task_id=?",
            (
                json.dumps(output_paths),
                json.dumps(stats),
                json.dumps([list(command) for command in commands or []]),
                _now(),
                run_id,
                task_id,
            ),
        )
        self.connection.commit()

    def fail_task(self, run_id: str, task_id: str, error: BaseException) -> None:
        self.connection.execute(
            "UPDATE tasks SET status='failed', error=?, finished_at=? "
            "WHERE run_id=? AND task_id=?",
            (str(error), _now(), run_id, task_id),
        )
        self.connection.commit()

    def status(self, run_id: Optional[str] = None) -> List[Dict[str, Any]]:
        if run_id:
            rows = self.connection.execute(
                "SELECT * FROM tasks WHERE run_id=? ORDER BY started_at", (run_id,)
            ).fetchall()
        else:
            rows = self.connection.execute(
                "SELECT * FROM runs ORDER BY created_at DESC"
            ).fetchall()
        return [dict(row) for row in rows]

    def latest_run_id(self) -> Optional[str]:
        row = self.connection.execute(
            "SELECT run_id FROM runs ORDER BY created_at DESC LIMIT 1"
        ).fetchone()
        return row["run_id"] if row else None
