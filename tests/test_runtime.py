import json
import sys
import threading
import time
from pathlib import Path

import pytest

from fmri_pipeline.commands import CommandRunner
from fmri_pipeline.runtime import (
    CancellationError,
    ResourceLimits,
    ResourceManager,
    ResourceRequest,
    SubjectWorkdirLock,
    SystemResources,
    TelemetryWriter,
    atomic_write_json,
    atomic_write_text_if_changed,
    resource_memory_contract,
    resolve_resource_limits,
)


def _system(available: float = 100.0) -> SystemResources:
    return SystemResources(
        logical_cpus=16,
        affinity_cpus=8,
        host_memory_gb=128.0,
        host_available_memory_gb=available,
        cgroup_memory_limit_gb=None,
        cgroup_memory_current_gb=None,
        effective_available_memory_gb=available,
    )


def test_resource_resolution_uses_available_memory_minus_reserve():
    limits, system = resolve_resource_limits(
        {
            "max_run_workers": 12,
            "memory_budget_gb": 80,
            "memory_reserve_gb": 30,
            "applywarp_memory_gb": 32,
        },
        system=_system(available=100),
    )

    assert system.affinity_cpus == 8
    assert limits.max_run_workers == 8
    assert limits.effective_memory_budget_gb == 70


def test_resource_resolution_defaults_mri_convert_to_24_gib():
    limits, _ = resolve_resource_limits(
        {
            "memory_budget_gb": 64,
            "memory_reserve_gb": 0,
        },
        system=_system(available=100),
    )

    assert limits.mri_convert_memory_gb == 24.0


def test_resource_resolution_rejects_a_task_that_can_never_fit():
    with pytest.raises(ValueError, match="cannot fit"):
        resolve_resource_limits(
            {
                "memory_budget_gb": 64,
                "memory_reserve_gb": 40,
                "applywarp_memory_gb": 32,
            },
            system=_system(available=64),
        )


def test_resource_manager_accounts_atomically_and_reports_wait_reason():
    limits = ResourceLimits(
        max_run_workers=2,
        max_heavy_workers=1,
        max_io_workers=1,
        memory_budget_gb=64,
        memory_reserve_gb=0,
        applywarp_memory_gb=32,
        mri_convert_memory_gb=8,
        effective_memory_budget_gb=64,
    )
    manager = ResourceManager(limits)
    request = ResourceRequest(
        heavy=1, io=1, memory_gb=32, resource_class="heavy"
    )
    first = manager.acquire(request, owner="first")
    acquired = threading.Event()

    def wait_for_slot():
        with manager.acquire(request, owner="second"):
            acquired.set()

    thread = threading.Thread(target=wait_for_slot)
    thread.start()
    deadline = time.monotonic() + 2
    while (
        manager.snapshot()["waiting"].get("second") != "heavy_tokens"
        and time.monotonic() < deadline
    ):
        time.sleep(0.01)

    assert manager.snapshot()["waiting"]["second"] == "heavy_tokens"
    assert not acquired.is_set()
    first.release()
    thread.join(timeout=2)
    assert acquired.is_set()
    snapshot = manager.snapshot()
    assert snapshot["peak"] == {
        "run": 0,
        "heavy": 1,
        "io": 1,
        "memory_gb": 32.0,
    }


def test_resource_manager_try_acquire_does_not_block_a_worker():
    manager = ResourceManager(
        ResourceLimits(
            max_run_workers=2,
            max_heavy_workers=1,
            max_io_workers=1,
            memory_budget_gb=64,
            memory_reserve_gb=0,
            applywarp_memory_gb=32,
            mri_convert_memory_gb=8,
            effective_memory_budget_gb=64,
        )
    )
    request = ResourceRequest(
        run=1,
        heavy=1,
        io=1,
        memory_gb=32,
        resource_class="heavy",
    )
    first = manager.try_acquire(request, owner="first")
    assert first is not None
    assert manager.try_acquire(request, owner="second") is None
    assert manager.snapshot()["waiting"]["second"] == "heavy_tokens"
    first.release()
    second = manager.try_acquire(request, owner="second")
    assert second is not None
    second.release()


def test_phase_lease_disables_duplicate_command_admission(tmp_path: Path):
    manager = ResourceManager(
        ResourceLimits(
            max_run_workers=1,
            max_heavy_workers=1,
            max_io_workers=1,
            memory_budget_gb=64,
            memory_reserve_gb=0,
            applywarp_memory_gb=32,
            mri_convert_memory_gb=8,
            effective_memory_budget_gb=64,
        )
    )
    tool = tmp_path / "applywarp"
    tool.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
    tool.chmod(0o755)
    request = manager.command_request([str(tool)])
    outer = manager.acquire(request, owner="phase")
    runner = CommandRunner(
        tmp_path / "root.jsonl",
        resources=manager,
    ).child(
        tmp_path / "phase.jsonl",
        command_level_admission=False,
    )
    outcome = {}

    def execute():
        try:
            outcome["result"] = runner.run([str(tool)])
        except BaseException as error:
            outcome["error"] = error

    thread = threading.Thread(target=execute)
    thread.start()
    thread.join(timeout=1)
    try:
        assert not thread.is_alive(), manager.snapshot()
        assert "error" not in outcome
        assert outcome["result"].returncode == 0
        assert manager.snapshot()["peak"]["heavy"] == 1
    finally:
        outer.release()
        thread.join(timeout=1)


def test_resource_memory_contract_flags_observed_overcommit():
    limits = ResourceLimits(
        applywarp_memory_gb=48,
        mri_convert_memory_gb=24,
    )
    contract = resource_memory_contract(
        limits,
        {
            "peak_rss_by_command_bytes": {
                "applywarp": 47 * 1024 ** 3,
                "mri_convert": 25 * 1024 ** 3,
            }
        },
    )

    assert contract["valid"] is False
    assert contract["commands"]["applywarp"]["within_reservation"] is True
    assert contract["commands"]["mri_convert"]["within_reservation"] is False


def test_atomic_text_if_changed_preserves_mtime(tmp_path: Path):
    output = tmp_path / "timing.txt"
    assert atomic_write_text_if_changed(output, "0.0\n0.5\n") is True
    before = output.stat()
    time.sleep(0.002)

    assert atomic_write_text_if_changed(output, "0.0\n0.5\n") is False
    unchanged = output.stat()
    assert unchanged.st_mtime_ns == before.st_mtime_ns

    assert atomic_write_text_if_changed(output, "0.0\n0.25\n") is True
    assert output.read_text(encoding="utf-8") == "0.0\n0.25\n"
    assert not list(tmp_path.glob(".timing.txt.*.tmp"))


def test_atomic_json_and_subject_lock(tmp_path: Path):
    report = tmp_path / "report.json"
    atomic_write_json(report, {"value": 1})
    atomic_write_json(report, {"value": 2})
    assert json.loads(report.read_text()) == {"value": 2}
    assert not list(tmp_path.glob(".report.json.*.tmp"))

    lock_path = tmp_path / "subject.lock"
    first = SubjectWorkdirLock(lock_path, plan_id="one", subject="sub-01")
    first.acquire()
    try:
        with pytest.raises(RuntimeError, match="another coordinator"):
            SubjectWorkdirLock(
                lock_path, plan_id="two", subject="sub-01"
            ).acquire()
        owner = json.loads(lock_path.read_text())
        assert owner["plan_id"] == "one"
        assert owner["subject"] == "sub-01"
    finally:
        first.release()

    second = SubjectWorkdirLock(lock_path, plan_id="two", subject="sub-01")
    with second:
        assert json.loads(lock_path.read_text())["plan_id"] == "two"
        with second:
            assert second.held
        assert second.held
        with pytest.raises(RuntimeError, match="another coordinator"):
            SubjectWorkdirLock(
                lock_path, plan_id="three", subject="sub-01"
            ).acquire()
    assert not second.held


def test_command_runner_emits_telemetry_and_uses_child_log(tmp_path: Path):
    telemetry = TelemetryWriter(tmp_path / "telemetry.jsonl")
    runner = CommandRunner(
        tmp_path / "root.jsonl",
        telemetry=telemetry,
        context={"task_id": "task-1", "session": "ses-01"},
        sample_interval_seconds=0.01,
    )
    activity_path = tmp_path / "task-1.activity.json"
    child = runner.child(
        tmp_path / "run-01.jsonl",
        context={"run": "01"},
        activity_path=activity_path,
    )
    result = child.run(
        [
            sys.executable,
            "-c",
            "import time; print('managed'); time.sleep(0.05)",
        ]
    )
    telemetry.close()

    assert result.returncode == 0
    assert result.stdout.strip() == "managed"
    assert not (tmp_path / "root.jsonl").exists()
    command_record = json.loads(
        (tmp_path / "run-01.jsonl").read_text().splitlines()[0]
    )
    assert command_record["pid"] == result.pid
    assert command_record["context"] == {
        "task_id": "task-1",
        "session": "ses-01",
        "run": "01",
    }
    samples = [
        json.loads(line)
        for line in (tmp_path / "telemetry.jsonl").read_text().splitlines()
    ]
    assert samples
    assert all(sample["task_id"] == "task-1" for sample in samples)
    assert telemetry.summary()["samples"] == len(samples)
    activity = json.loads(activity_path.read_text(encoding="utf-8"))
    assert activity["state"] == "completed"
    assert activity["pid"] == result.pid
    assert isinstance(activity["start_ticks"], int)
    assert activity["returncode"] == 0
    assert activity["argv"] == result.command
    assert activity["context"] == command_record["context"]


def test_command_runner_cancellation_terminates_process_group(tmp_path: Path):
    runner = CommandRunner(
        tmp_path / "commands.jsonl",
        sample_interval_seconds=0.05,
        termination_grace_seconds=0.2,
    )
    outcome = {}

    def execute():
        try:
            runner.run(
                [
                    sys.executable,
                    "-c",
                    (
                        "import subprocess,sys,time;"
                        "subprocess.Popen([sys.executable,'-c','import time;"
                        "time.sleep(30)']);time.sleep(30)"
                    ),
                ]
            )
        except BaseException as error:
            outcome["error"] = error

    thread = threading.Thread(target=execute)
    thread.start()
    deadline = time.monotonic() + 3
    while not runner._registry.snapshot() and time.monotonic() < deadline:
        time.sleep(0.01)
    assert runner._registry.snapshot()

    runner.cancel_all("test shutdown")
    thread.join(timeout=3)

    assert not thread.is_alive()
    assert isinstance(outcome.get("error"), CancellationError)
    assert not runner._registry.snapshot()
    record = json.loads(
        (tmp_path / "commands.jsonl").read_text().splitlines()[0]
    )
    assert record["cancelled"] is True
    assert record["returncode"] < 0
