import json
from pathlib import Path

import sqlite3
import threading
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


def test_planned_task_transitions_persist_dependencies_and_validation(tmp_path: Path):
    state = StateStore(tmp_path / "state.sqlite")
    try:
        run_id = state.create_run(
            tmp_path / "pipeline.yaml", run_id="run1", plan_id="plan-1"
        )
        state.register_task(
            run_id,
            "preprocess:sub-01:ses-01:run-01",
            "preprocess_run",
            "signature",
            plan_id="plan-1",
            dependencies=["fieldmap", "anatomy"],
        )
        state.set_task_status(
            run_id,
            "preprocess:sub-01:ses-01:run-01",
            "ready",
        )
        state.start_task(
            run_id,
            "preprocess:sub-01:ses-01:run-01",
            "preprocess_run",
            "signature",
        )
        artifact = tmp_path / "run.nii.gz"
        artifact.write_bytes(b"validated")
        state.finish_task(
            run_id,
            "preprocess:sub-01:ses-01:run-01",
            [artifact],
            validation={"valid": True, "shape": [2, 2, 2, 3]},
        )

        record = state.task_record(
            run_id, "preprocess:sub-01:ses-01:run-01"
        )
        assert record["status"] == "completed"
        assert record["attempt"] == 1
        assert json.loads(record["dependencies_json"]) == [
            "fieldmap",
            "anatomy",
        ]
        assert json.loads(record["validation_json"])["valid"] is True
    finally:
        state.close()


def test_illegal_transition_and_plan_drift_are_rejected(tmp_path: Path):
    state = StateStore(tmp_path / "state.sqlite")
    try:
        run_id = state.create_run(
            tmp_path / "pipeline.yaml", run_id="run1", plan_id="plan-1"
        )
        state.register_task(
            run_id,
            "task",
            "preprocess_run",
            "signature",
            plan_id="plan-1",
        )
        with pytest.raises(ValueError, match="illegal task transition"):
            state.set_task_status(run_id, "task", "completed")
        with pytest.raises(ValueError, match="frozen execution plan"):
            state.register_task(
                run_id,
                "task",
                "preprocess_run",
                "changed",
                plan_id="plan-1",
            )
    finally:
        state.close()


def test_recovery_marks_only_running_tasks_interrupted(tmp_path: Path):
    state = StateStore(tmp_path / "state.sqlite")
    try:
        run_id = state.create_run(
            tmp_path / "pipeline.yaml", run_id="run1", plan_id="plan-1"
        )
        for task in ("running", "pending"):
            state.register_task(
                run_id, task, task, task, plan_id="plan-1"
            )
        state.start_task(run_id, "running", "running", "running")

        assert state.recover_running_tasks(plan_id="plan-1") == 1
        assert state.task_record(run_id, "running")["status"] == "interrupted"
        assert state.task_record(run_id, "pending")["status"] == "pending"
    finally:
        state.close()


def test_worker_thread_cannot_mutate_state(tmp_path: Path):
    state = StateStore(tmp_path / "state.sqlite")
    errors = []

    def mutate():
        try:
            state.create_run(tmp_path / "pipeline.yaml", run_id="worker")
        except BaseException as error:
            errors.append(error)

    thread = threading.Thread(target=mutate)
    thread.start()
    thread.join()
    try:
        assert len(errors) == 1
        assert "coordinator thread" in str(errors[0])
    finally:
        state.close()
