import json
from pathlib import Path

import pytest

from fmri_pipeline.plans import (
    ImmutablePlanError,
    file_identity,
    load_plan,
    seal_plan,
    write_or_validate_plan,
)
from fmri_pipeline.scheduler import (
    DependencyTracker,
    QueueTask,
    RoundRobinRunQueue,
)


def test_immutable_plan_is_content_addressed_and_reused(tmp_path: Path):
    path = tmp_path / "plan.json"
    first = seal_plan(kind="preprocess", content={"sessions": ["ses-01"]})
    written = write_or_validate_plan(path, first)
    second = seal_plan(kind="preprocess", content={"sessions": ["ses-01"]})
    reused = write_or_validate_plan(path, second)

    assert written["plan_id"] == second["plan_id"]
    assert reused == written
    assert load_plan(path) == written

    changed = seal_plan(
        kind="preprocess", content={"sessions": ["ses-01", "ses-02"]}
    )
    with pytest.raises(ImmutablePlanError, match="disagrees"):
        write_or_validate_plan(path, changed)


def test_plan_loader_detects_manual_mutation(tmp_path: Path):
    path = tmp_path / "plan.json"
    write_or_validate_plan(
        path,
        seal_plan(kind="preprocess", content={"runs": ["01"]}),
    )
    payload = json.loads(path.read_text())
    payload["runs"].append("02")
    path.write_text(json.dumps(payload))

    with pytest.raises(ImmutablePlanError, match="content hash"):
        load_plan(path)


def test_file_identity_detects_same_size_content_change(tmp_path: Path):
    path = tmp_path / "input.json"
    path.write_text("first")
    first = file_identity(path)
    path.write_text("other")
    second = file_identity(path)

    assert first["size"] == second["size"]
    assert first["sha256"] != second["sha256"]


def test_dependency_failure_propagates_without_using_a_worker_slot():
    tracker = DependencyTracker(
        {
            "registration": ["ses01-run01"],
            "ses01-run01": [],
            "ses02-run01": ["registration"],
            "ses02-finalize": ["ses02-run01"],
        }
    )
    assert tracker.status("ses01-run01") == "ready"
    assert tracker.status("ses02-run01") == "pending"
    assert tracker.wait_reason("ses02-run01") == "dependencies:registration"

    tracker.set_status("ses01-run01", "failed")

    assert tracker.status("registration") == "blocked_dependency"
    assert tracker.status("ses02-run01") == "blocked_dependency"
    assert tracker.status("ses02-finalize") == "blocked_dependency"


def test_round_robin_prioritizes_critical_run_and_preserves_run_order():
    queue = RoundRobinRunQueue(["ses-01", "ses-02", "ses-03"])
    queue.add(
        [
            QueueTask("s1-r2", "ses-01", "02"),
            QueueTask("s1-r1", "ses-01", "01", critical=True),
            QueueTask("s2-r2", "ses-02", "02"),
            QueueTask("s2-r1", "ses-02", "01"),
            QueueTask("s3-r1", "ses-03", "01"),
        ]
    )

    selected = [queue.pop() for _ in range(5)]

    assert [task.task_id for task in selected] == [
        "s1-r1",
        "s1-r2",
        "s2-r1",
        "s3-r1",
        "s2-r2",
    ]


def test_newly_ready_session_joins_rotation_without_starvation():
    queue = RoundRobinRunQueue(["ses-01", "ses-02"])
    queue.add(
        [
            QueueTask("s1-r1", "ses-01", "01"),
            QueueTask("s1-r2", "ses-01", "02"),
            QueueTask("s1-r3", "ses-01", "03"),
        ]
    )
    assert queue.pop().task_id == "s1-r1"
    queue.add(
        [
            QueueTask("s2-r1", "ses-02", "01"),
            QueueTask("s2-r2", "ses-02", "02"),
        ]
    )

    assert [queue.pop().task_id for _ in range(4)] == [
        "s2-r1",
        "s1-r2",
        "s2-r2",
        "s1-r3",
    ]
    assert queue.pop() is None
