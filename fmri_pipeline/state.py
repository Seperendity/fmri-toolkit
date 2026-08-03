"""SQLite-backed pipeline run and coordinator-owned task state."""

from __future__ import annotations

import json
import sqlite3
import threading
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Union


TASK_STATES = frozenset(
    {
        "pending",
        "ready",
        "running",
        "completed",
        "failed",
        "blocked_dependency",
        "interrupted",
        "stale",
    }
)

LEGAL_TASK_TRANSITIONS = {
    "pending": {"ready", "blocked_dependency", "interrupted", "stale"},
    "ready": {"running", "blocked_dependency", "interrupted", "stale"},
    "running": {"completed", "failed", "interrupted", "stale"},
    "completed": {"running", "stale"},
    "failed": {"ready", "running", "stale"},
    "blocked_dependency": {"ready", "interrupted", "stale"},
    "interrupted": {"ready", "running", "stale"},
    "stale": {"ready", "running"},
}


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
    """State store whose connection and mutations belong to its creator thread."""

    def __init__(self, path: Union[Path, str]):
        self.path = Path(path)
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._owner_thread = threading.get_ident()
        self.connection = sqlite3.connect(str(self.path))
        self.connection.row_factory = sqlite3.Row
        self._initialize()

    def _assert_owner(self) -> None:
        if threading.get_ident() != self._owner_thread:
            raise RuntimeError(
                "StateStore mutations must run on the coordinator thread"
            )

    def close(self) -> None:
        self._assert_owner()
        self.connection.close()

    def _initialize(self) -> None:
        self._assert_owner()
        self.connection.executescript(
            """
            CREATE TABLE IF NOT EXISTS runs (
                run_id TEXT PRIMARY KEY,
                config_path TEXT NOT NULL,
                status TEXT NOT NULL,
                created_at TEXT NOT NULL,
                updated_at TEXT NOT NULL,
                plan_id TEXT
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
                plan_id TEXT,
                dependencies_json TEXT,
                validation_json TEXT,
                wait_reason TEXT,
                attempt INTEGER NOT NULL DEFAULT 0,
                updated_at TEXT,
                PRIMARY KEY (run_id, task_id),
                FOREIGN KEY (run_id) REFERENCES runs(run_id)
            );
            """
        )
        self._add_columns(
            "runs",
            {
                "plan_id": "TEXT",
            },
        )
        self._add_columns(
            "tasks",
            {
                "output_stats_json": "TEXT",
                "plan_id": "TEXT",
                "dependencies_json": "TEXT",
                "validation_json": "TEXT",
                "wait_reason": "TEXT",
                "attempt": "INTEGER NOT NULL DEFAULT 0",
                "updated_at": "TEXT",
            },
        )
        self.connection.commit()

    def _add_columns(self, table: str, definitions: Mapping[str, str]) -> None:
        columns = {
            row[1]
            for row in self.connection.execute(
                f"PRAGMA table_info({table})"
            ).fetchall()
        }
        for name, definition in definitions.items():
            if name not in columns:
                self.connection.execute(
                    f"ALTER TABLE {table} ADD COLUMN {name} {definition}"
                )

    def create_run(
        self,
        config_path: Union[Path, str],
        run_id: Optional[str] = None,
        *,
        plan_id: Optional[str] = None,
    ) -> str:
        self._assert_owner()
        identifier = run_id or uuid.uuid4().hex[:12]
        existing = self.connection.execute(
            "SELECT config_path, plan_id FROM runs WHERE run_id=?", (identifier,)
        ).fetchone()
        if (
            existing
            and Path(existing["config_path"]).resolve()
            != Path(config_path).resolve()
        ):
            raise ValueError(
                f"run_id {identifier!r} already belongs to {existing['config_path']}"
            )
        if (
            existing
            and plan_id is not None
            and existing["plan_id"] not in (None, plan_id)
        ):
            raise ValueError(
                f"run_id {identifier!r} belongs to plan {existing['plan_id']}"
            )
        now = _now()
        self.connection.execute(
            """
            INSERT OR IGNORE INTO runs(
                run_id, config_path, status, created_at, updated_at, plan_id
            ) VALUES (?, ?, 'running', ?, ?, ?)
            """,
            (identifier, str(config_path), now, now, plan_id),
        )
        self.connection.execute(
            """
            UPDATE runs
            SET status='running', updated_at=?, plan_id=COALESCE(plan_id, ?)
            WHERE run_id=?
            """,
            (now, plan_id, identifier),
        )
        self.connection.commit()
        return identifier

    def set_run_status(self, run_id: str, status: str) -> None:
        self._assert_owner()
        self.connection.execute(
            "UPDATE runs SET status=?, updated_at=? WHERE run_id=?",
            (status, _now(), run_id),
        )
        self.connection.commit()

    def register_task(
        self,
        run_id: str,
        task_id: str,
        stage: str,
        signature: str,
        *,
        plan_id: Optional[str] = None,
        dependencies: Sequence[str] = (),
        status: str = "pending",
    ) -> None:
        self._assert_owner()
        if status not in TASK_STATES:
            raise ValueError(f"invalid task status: {status}")
        now = _now()
        dependencies_json = json.dumps(list(dependencies))
        self.connection.execute(
            """
            INSERT OR IGNORE INTO tasks(
                run_id, task_id, stage, status, signature, plan_id,
                dependencies_json, attempt, updated_at
            ) VALUES (?, ?, ?, ?, ?, ?, ?, 0, ?)
            """,
            (
                run_id,
                task_id,
                stage,
                status,
                signature,
                plan_id,
                dependencies_json,
                now,
            ),
        )
        existing = self.connection.execute(
            """
            SELECT stage, signature, plan_id, dependencies_json
            FROM tasks WHERE run_id=? AND task_id=?
            """,
            (run_id, task_id),
        ).fetchone()
        if existing is None:
            raise RuntimeError(f"failed to register task {task_id}")
        if (
            existing["stage"] != stage
            or existing["signature"] != signature
            or existing["plan_id"] not in (None, plan_id)
            or json.loads(existing["dependencies_json"] or "[]")
            != list(dependencies)
        ):
            raise ValueError(
                f"task {task_id!r} disagrees with the frozen execution plan"
            )
        if existing["plan_id"] is None and plan_id is not None:
            self.connection.execute(
                "UPDATE tasks SET plan_id=?, updated_at=? "
                "WHERE run_id=? AND task_id=?",
                (plan_id, now, run_id, task_id),
            )
        self.connection.commit()

    def task_record(
        self, run_id: str, task_id: str
    ) -> Optional[Dict[str, Any]]:
        row = self.connection.execute(
            "SELECT * FROM tasks WHERE run_id=? AND task_id=?",
            (run_id, task_id),
        ).fetchone()
        return dict(row) if row else None

    def set_task_status(
        self,
        run_id: str,
        task_id: str,
        status: str,
        *,
        wait_reason: Optional[str] = None,
        error: Optional[Union[str, BaseException]] = None,
    ) -> None:
        self._assert_owner()
        if status not in TASK_STATES:
            raise ValueError(f"invalid task status: {status}")
        row = self.connection.execute(
            "SELECT status FROM tasks WHERE run_id=? AND task_id=?",
            (run_id, task_id),
        ).fetchone()
        if row is None:
            raise KeyError(f"unknown task: {task_id}")
        current = str(row["status"])
        if status != current and status not in LEGAL_TASK_TRANSITIONS[current]:
            raise ValueError(
                f"illegal task transition for {task_id}: {current} -> {status}"
            )
        finished_at = _now() if status in {
            "completed",
            "failed",
            "blocked_dependency",
            "interrupted",
        } else None
        self.connection.execute(
            """
            UPDATE tasks
            SET status=?, wait_reason=?, error=?, updated_at=?,
                finished_at=COALESCE(?, finished_at)
            WHERE run_id=? AND task_id=?
            """,
            (
                status,
                wait_reason,
                str(error) if error is not None else None,
                _now(),
                finished_at,
                run_id,
                task_id,
            ),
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
            """
            SELECT status, signature, outputs_json, output_stats_json
            FROM tasks WHERE run_id=? AND task_id=?
            """,
            (run_id, task_id),
        ).fetchone()
        if (
            not row
            or row["status"] != "completed"
            or row["signature"] != signature
        ):
            return False
        return _outputs_are_current(row["outputs_json"], row["output_stats_json"])

    def start_task(
        self, run_id: str, task_id: str, stage: str, signature: str
    ) -> None:
        self._assert_owner()
        now = _now()
        self.connection.execute(
            """
            INSERT INTO tasks(
                run_id, task_id, stage, status, signature, started_at,
                attempt, updated_at
            )
            VALUES (?, ?, ?, 'running', ?, ?, 1, ?)
            ON CONFLICT(run_id, task_id) DO UPDATE SET
              stage=excluded.stage, status='running',
              signature=excluded.signature,
              command_json=NULL, outputs_json=NULL,
              output_stats_json=NULL, validation_json=NULL,
              error=NULL, wait_reason=NULL,
              started_at=excluded.started_at, finished_at=NULL,
              attempt=COALESCE(tasks.attempt, 0) + 1,
              updated_at=excluded.updated_at
            """,
            (run_id, task_id, stage, signature, now, now),
        )
        self.connection.commit()

    def finish_task(
        self,
        run_id: str,
        task_id: str,
        outputs: Iterable[Union[Path, str]],
        commands: Optional[Iterable[Iterable[str]]] = None,
        *,
        validation: Optional[Mapping[str, object]] = None,
    ) -> None:
        self._assert_owner()
        output_paths = [str(path) for path in outputs]
        stats = _output_stats(output_paths)
        now = _now()
        cursor = self.connection.execute(
            """
            UPDATE tasks
            SET status='completed', outputs_json=?, output_stats_json=?,
                command_json=?, validation_json=?, error=NULL,
                wait_reason=NULL, finished_at=?, updated_at=?
            WHERE run_id=? AND task_id=?
            """,
            (
                json.dumps(output_paths),
                json.dumps(stats),
                json.dumps([list(command) for command in commands or []]),
                json.dumps(dict(validation)) if validation is not None else None,
                now,
                now,
                run_id,
                task_id,
            ),
        )
        if cursor.rowcount != 1:
            raise KeyError(f"unknown task: {task_id}")
        self.connection.commit()

    def fail_task(
        self,
        run_id: str,
        task_id: str,
        error: BaseException,
        *,
        status: str = "failed",
    ) -> None:
        self._assert_owner()
        if status not in {"failed", "interrupted", "blocked_dependency"}:
            raise ValueError(f"invalid failure status: {status}")
        now = _now()
        cursor = self.connection.execute(
            """
            UPDATE tasks
            SET status=?, error=?, finished_at=?, updated_at=?
            WHERE run_id=? AND task_id=?
            """,
            (status, str(error), now, now, run_id, task_id),
        )
        if cursor.rowcount != 1:
            raise KeyError(f"unknown task: {task_id}")
        self.connection.commit()

    def recover_running_tasks(
        self,
        *,
        run_id: Optional[str] = None,
        plan_id: Optional[str] = None,
    ) -> int:
        self._assert_owner()
        clauses = ["status='running'"]
        parameters: List[object] = []
        if run_id is not None:
            clauses.append("run_id=?")
            parameters.append(run_id)
        if plan_id is not None:
            clauses.append("plan_id=?")
            parameters.append(plan_id)
        now = _now()
        cursor = self.connection.execute(
            f"""
            UPDATE tasks
            SET status='interrupted',
                error='coordinator exited before task state commit',
                finished_at=?, updated_at=?
            WHERE {' AND '.join(clauses)}
            """,
            (now, now, *parameters),
        )
        self.connection.commit()
        return int(cursor.rowcount)

    def tasks_for_plan(self, plan_id: str) -> List[Dict[str, Any]]:
        rows = self.connection.execute(
            """
            SELECT * FROM tasks
            WHERE plan_id=?
            ORDER BY task_id
            """,
            (plan_id,),
        ).fetchall()
        return [dict(row) for row in rows]

    def status(self, run_id: Optional[str] = None) -> List[Dict[str, Any]]:
        if run_id:
            rows = self.connection.execute(
                """
                SELECT * FROM tasks
                WHERE run_id=?
                ORDER BY COALESCE(started_at, updated_at), task_id
                """,
                (run_id,),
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
