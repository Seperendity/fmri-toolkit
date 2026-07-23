from pathlib import Path

import sqlite3
import pytest

from fmri_pipeline.state import StateStore


def test_completed_task_is_reused_only_with_matching_signature_and_artifact(
    tmp_path: Path,
):
    state = StateStore(tmp_path / "state.sqlite")
    try:
        run_id = state.create_run(tmp_path / "pipeline.yaml", run_id="run1")
        artifact = tmp_path / "artifact.txt"
        artifact.write_text("ok", encoding="utf-8")
        state.start_task(run_id, "task", "stage", "sig1")
        state.finish_task(run_id, "task", [artifact])
        assert state.task_is_reusable(run_id, "task", "sig1")
        assert state.reusable_task_outputs("task", "sig1") == [artifact]
        assert not state.task_is_reusable(run_id, "task", "sig2")
        artifact.write_text("changed", encoding="utf-8")
        assert not state.task_is_reusable(run_id, "task", "sig1")
        assert state.reusable_task_outputs("task", "sig1") is None
        state.finish_task(run_id, "task", [artifact])
        artifact.unlink()
        assert state.reusable_task_outputs("task", "sig1") is None
        assert not state.task_is_reusable(run_id, "task", "sig1")
    finally:
        state.close()


def test_run_id_cannot_be_reused_for_a_different_config(tmp_path: Path):
    state = StateStore(tmp_path / "state.sqlite")
    try:
        state.create_run(tmp_path / "one.yaml", run_id="run1")
        with pytest.raises(ValueError, match="already belongs"):
            state.create_run(tmp_path / "two.yaml", run_id="run1")
    finally:
        state.close()


def test_existing_state_database_is_migrated_for_artifact_stats(tmp_path: Path):
    path = tmp_path / "state.sqlite"
    connection = sqlite3.connect(path)
    connection.execute(
        "CREATE TABLE tasks (run_id TEXT, task_id TEXT, stage TEXT, status TEXT, "
        "signature TEXT, command_json TEXT, outputs_json TEXT, error TEXT, "
        "started_at TEXT, finished_at TEXT)"
    )
    connection.commit()
    connection.close()

    state = StateStore(path)
    try:
        columns = {
            row[1]
            for row in state.connection.execute("PRAGMA table_info(tasks)").fetchall()
        }
        assert "output_stats_json" in columns
    finally:
        state.close()
