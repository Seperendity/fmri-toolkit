import json
import shutil
import socket
import subprocess
import sys
import threading
import time
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest
import yaml

import fmri_pipeline.preprocess_batch as preprocess_batch_module

from fmri_pipeline.batch import _write_batch_files
from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.preprocess_batch import (
    BatchPreprocessCoordinator,
    run_preprocess_sessions,
)
from fmri_pipeline.plans import ImmutablePlanError, task_signature
from fmri_pipeline.runtime import (
    SubjectWorkdirLock,
    SystemResources,
    atomic_write_json,
    process_start_ticks,
)
from fmri_pipeline.state import StateStore
from test_config import minimal_config


def _system() -> SystemResources:
    return SystemResources(
        logical_cpus=8,
        affinity_cpus=8,
        host_memory_gb=128,
        host_available_memory_gb=96,
        cgroup_memory_limit_gb=None,
        cgroup_memory_current_gb=None,
        effective_available_memory_gb=96,
    )


def _image(path: Path, volumes: int = 3) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    shape = (2, 2, 2, volumes) if volumes > 1 else (2, 2, 2)
    nib.save(
        nib.Nifti1Image(np.ones(shape, dtype=np.float32), np.eye(4)),
        path,
    )


def _mgh(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    nib.save(
        nib.MGHImage(
            np.ones((4, 1, 1), dtype=np.float32),
            np.eye(4),
        ),
        path,
    )


def _surface(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    coordinates = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=np.float32,
    )
    faces = np.asarray([[0, 1, 2], [0, 2, 3]], dtype=np.int32)
    nib.freesurfer.io.write_geometry(str(path), coordinates, faces)


def _write_prepare_file(path: Path) -> None:
    if path.name.endswith(".nii.gz"):
        _image(path, volumes=1)
    elif path.suffix == ".mgz":
        _mgh(path)
    elif path.name in {"lh.white", "rh.white"}:
        _surface(path)
    else:
        raise AssertionError(f"unexpected preparation output: {path}")


def _write_prepare_outputs(task) -> dict:
    outputs = [Path(value) for value in task["expected_outputs"]]
    for path in outputs:
        _write_prepare_file(path)
    return {
        "outputs": outputs,
        "validation": {"valid": True},
    }


def _write_prerequisites(
    shared_preproc: Path,
    subjects_dir: Path,
    sessions,
) -> None:
    anatomy = shared_preproc / "sub-01" / "ses-01" / "anat_fieldmap"
    for name in (
        "T1_brain.nii.gz",
        "T1_brain_mixeltype.nii.gz",
        "T1_brain_pve_0.nii.gz",
        "T1_brain_pve_1.nii.gz",
        "T1_brain_pve_2.nii.gz",
        "T1_brain_pveseg.nii.gz",
        "T1_brain_restore.nii.gz",
        "T1_brain_seg.nii.gz",
        "T1_wmseg.nii.gz",
        "T1_gm_mask.nii.gz",
    ):
        path = anatomy / name
        _write_prepare_file(path)
    for session in sessions:
        fieldmap = shared_preproc / "sub-01" / session / "anat_fieldmap"
        for name in (
            "fmap_mag_brain1.nii.gz",
            "fmap_mag_brain.nii.gz",
            "fmap_rads.nii.gz",
        ):
            path = fieldmap / name
            _write_prepare_file(path)
    fs_subject = subjects_dir / "sub01"
    for relative in ("mri/brainmask.mgz", "surf/lh.white", "surf/rh.white"):
        path = fs_subject / relative
        _write_prepare_file(path)


def _batch(tmp_path: Path, run_counts=(3, 2, 2)) -> Path:
    work = tmp_path / "subject-work"
    shared_preproc = work / "preproc"
    subjects_dir = tmp_path / "subjects"
    sessions = []
    for index, count in enumerate(run_counts, start=1):
        session = f"ses-{index:02d}"
        session_work = work / session
        data = minimal_config(session_work)
        source_dir = tmp_path / "dicom" / session
        source_dir.mkdir(parents=True)
        data["dataset"]["root"] = str(source_dir)
        data["outputs"]["workdir"] = str(work)
        data["outputs"]["preproc_dir"] = str(shared_preproc)
        data["outputs"]["qc_dir"] = str(session_work / "qc")
        data["outputs"]["logs_dir"] = str(session_work / "logs")
        data["outputs"]["state_db"] = str(session_work / "state.sqlite")
        data["selection"]["sessions"] = [session]
        runs = [f"{run:02d}" for run in range(1, count + 1)]
        data["selection"]["runs"] = runs
        data["glm"]["design"]["selected_run_indices"] = list(range(count))
        data["freesurfer"]["subjects_dir"] = str(subjects_dir)
        if index > 1:
            data["anatomical"]["t1_selector"] = {
                "strategy": "shared_session_preprocessed",
                "source_session": "ses-01",
                "t1_path": str(
                    work
                    / "ses-01"
                    / "work"
                    / "bids"
                    / "sub-01"
                    / "ses-01"
                    / "anat"
                    / "sub-01_ses-01_T1w.nii.gz"
                ),
                "preproc_dir": str(
                    shared_preproc / "sub-01" / "ses-01" / "anat_fieldmap"
                ),
            }
        config = PipelineConfig.from_dict(data)
        config_path = config.save(session_work / "pipeline.yaml")
        dcm_config = Path(config.data["conversion"]["dcm2bids_config"])
        dcm_config.parent.mkdir(parents=True, exist_ok=True)
        dcm_config.write_text("{}\n", encoding="utf-8")
        (session_work / "run_manifest.json").write_text(
            json.dumps(
                {
                    "series": [
                        {"series_number": index, "kind": "bold"}
                        for index, _run in enumerate(runs, start=1)
                    ],
                    "run_mapping": [
                        {
                            "run": run,
                            "series_number": index,
                            "series_description": f"TASK{index}",
                            "selected": True,
                        }
                        for index, run in enumerate(runs, start=1)
                    ],
                }
            ),
            encoding="utf-8",
        )
        bids = Path(config.data["outputs"]["bids_dir"])
        for run in runs:
            bold = (
                bids
                / "sub-01"
                / session
                / "func"
                / f"sub-01_{session}_task-visual_run-{run}_bold.nii.gz"
            )
            _image(bold)
            bold.with_name(bold.name[:-7] + ".json").write_text(
                json.dumps(
                    {
                        "RepetitionTime": 1.5,
                        "SliceTiming": [0.0, 0.75],
                        "EffectiveEchoSpacing": 0.000275003,
                        "PhaseEncodingDirection": "j-",
                    }
                ),
                encoding="utf-8",
            )
        sessions.append(
            {
                "session": session,
                "acquisition_time": f"202501{index:02d}120000000000",
                "time_source": "test",
                "source_dir": config.data["dataset"]["root"],
                "config": str(config_path),
                "has_t1": index == 1,
                "t1_source": "dicom" if index == 1 else "shared_ses-01",
                "anatomy_source_session": "ses-01",
                "runs": runs,
            }
        )
    _write_prerequisites(
        shared_preproc,
        subjects_dir,
        [item["session"] for item in sessions],
    )
    batch_path = work / "batch.yaml"
    batch_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": 1,
        "subject": "sub-01",
        "workdir": str(work),
        "anatomy_session": "ses-01",
        "review": {
            "session_order": "confirmed",
            "confirmed_by": "test",
        },
        "batch_execution": {
            "max_run_workers": 2,
            "max_heavy_workers": 2,
            "max_io_workers": 2,
            "memory_budget_gb": 64,
            "memory_reserve_gb": 0,
            "applywarp_memory_gb": 1,
            "mri_convert_memory_gb": 1,
            "resource_sample_interval_seconds": 0.05,
            "max_attempts": 1,
        },
        "sessions": sessions,
    }
    _write_batch_files(batch_path, payload)
    return batch_path


def _write_run_outputs(task) -> dict:
    outputs = [Path(value) for value in task["expected_outputs"]]
    phase = str(task["phase"])
    if phase == "epi_ready":
        timing, mc, motion, mean, warp, one_volume = outputs
        timing.parent.mkdir(parents=True, exist_ok=True)
        timing.write_text("0.0\n0.5\n", encoding="utf-8")
        _image(mc)
        motion.write_text(
            "0 0 0 0 0 0\n" * 3,
            encoding="utf-8",
        )
        _image(mean, volumes=1)
        _image(warp, volumes=1)
        _image(one_volume, volumes=1)
    elif phase in {"applywarp", "downsample"}:
        _image(outputs[0])
    else:
        raise AssertionError(f"unexpected run phase: {phase}")
    return {
        "run": task["run"],
        "phase": phase,
        "outputs": outputs,
        "validation": {"valid": True},
        "recovered_existing_output": False,
    }


def _write_registration(task) -> dict:
    outputs = [Path(value) for value in task["expected_outputs"]]
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("registration", encoding="utf-8")
    return {
        "outputs": outputs,
        "validation": {"valid": True},
    }


def test_mri_convert_memory_override_is_frozen_in_plan(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 1))
    report = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        mri_convert_memory_gb=24,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )

    assert report["valid"] is True, report
    assert report["resources"]["limits"]["mri_convert_memory_gb"] == 24.0
    plan = json.loads(
        batch.with_name("batch_preprocess_plan.json").read_text(
            encoding="utf-8"
        )
    )
    assert plan["resources"]["cli_overrides"]["mri_convert_memory_gb"] == 24
    downsample = [
        task
        for task in plan["tasks"]
        if task["task_type"] == "preprocess_run_downsample"
    ]
    assert downsample
    assert all(
        task["resource_policy"]["memory_gb"] == 24.0
        for task in downsample
    )


def test_report_invalid_when_observed_memory_exceeds_reservation(
    tmp_path: Path, monkeypatch
):
    batch = _batch(tmp_path, run_counts=(1, 1))

    def overcommitted_summary(_self):
        return {
            "samples": 1,
            "peak_rss_bytes": 2 * 1024 ** 3,
            "peak_rss_gb": 2.0,
            "peak_rss_by_command_bytes": {
                "mri_convert": 2 * 1024 ** 3,
            },
        }

    monkeypatch.setattr(
        preprocess_batch_module.TelemetryWriter,
        "summary",
        overcommitted_summary,
    )
    report = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )

    assert report["status"] == "completed"
    assert report["valid"] is False
    assert report["resource_contract"]["valid"] is False
    check = report["resource_contract"]["commands"]["mri_convert"]
    assert check["reserved_memory_gb"] == 1.0
    assert check["observed_peak_rss_gb"] == 2.0
    assert check["within_reservation"] is False


def test_cross_session_queue_rolls_refills_and_resumes(
    tmp_path: Path, monkeypatch
):
    batch = _batch(tmp_path)
    lock = threading.Lock()
    active = 0
    peak = 0
    events = []
    run03_started = threading.Event()
    later_epi_started = threading.Event()

    def run_worker(task):
        nonlocal active, peak
        phase = str(task["phase"])
        with lock:
            active += 1
            peak = max(peak, active)
            events.append(
                (
                    "start",
                    task["session"],
                    task["run"],
                    phase,
                    time.monotonic(),
                )
            )
        try:
            if phase == "epi_ready":
                if task["session"] != "ses-01":
                    later_epi_started.set()
                if task["session"] == "ses-01" and task["run"] == "01":
                    time.sleep(0.02)
                elif task["session"] == "ses-01" and task["run"] == "02":
                    if not run03_started.wait(timeout=2):
                        raise AssertionError(
                            "run-03 did not refill the available slot"
                        )
                elif task["session"] == "ses-01" and task["run"] == "03":
                    run03_started.set()
                    time.sleep(0.03)
                else:
                    time.sleep(0.01)
            else:
                time.sleep(0.002)
            return _write_run_outputs(task)
        finally:
            with lock:
                events.append(
                    (
                        "end",
                        task["session"],
                        task["run"],
                        phase,
                        time.monotonic(),
                    )
                )
                active -= 1

    def registration_worker(task):
        if not later_epi_started.wait(timeout=2):
            raise AssertionError(
                "later-session volume preprocessing waited for registration"
            )
        result = _write_registration(task)
        events.append(
            (
                "registration",
                "ses-01",
                "01",
                task["phase"],
                time.monotonic(),
            )
        )
        return result

    report_refill_states = []
    original_write_report = BatchPreprocessCoordinator._write_report

    def assert_refilled_before_report(self, status):
        run01 = "preprocess_func:sub-01:ses-01:run-01:downsample"
        run03 = "preprocess_func:sub-01:ses-01:run-03:epi_ready"
        if self.graph.status(run01) == "completed":
            report_refill_states.append(self.graph.status(run03))
        return original_write_report(self, status)

    monkeypatch.setattr(
        BatchPreprocessCoordinator,
        "_write_report",
        assert_refilled_before_report,
    )

    report = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=run_worker,
        registration_worker=registration_worker,
    )

    assert report["valid"] is True, report
    assert report["status"] == "completed"
    assert peak == 2
    assert report["resources"]["peak"]["run"] == 2
    starts = {
        (session, run, phase): timestamp
        for event, session, run, phase, timestamp in events
        if event == "start"
    }
    ends = {
        (session, run, phase): timestamp
        for event, session, run, phase, timestamp in events
        if event == "end"
    }
    # run-03 backfills the slot freed by run-01; it does not wait for run-02.
    assert starts[("ses-01", "03", "epi_ready")] < ends[
        ("ses-01", "02", "epi_ready")
    ]
    assert report_refill_states
    assert report_refill_states[0] in {"ready", "running", "completed"}
    registration_times = [
        timestamp
        for event, _, _, _, timestamp in events
        if event == "registration"
    ]
    later_start = min(
        timestamp
        for (session, _, phase), timestamp in starts.items()
        if session != "ses-01" and phase == "epi_ready"
    )
    assert registration_times
    assert later_start <= min(registration_times)
    assert [item["session"] for item in report["sessions"]] == [
        "ses-01",
        "ses-02",
        "ses-03",
    ]

    def unexpected(_task):
        raise AssertionError("validated completed task must not rerun")

    resumed = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=unexpected,
        registration_worker=unexpected,
    )
    assert resumed["valid"] is True
    assert all(
        len(session["completed_runs"]) > 0
        for session in resumed["sessions"]
    )


def test_resume_adopts_matching_orphan_before_retry(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 1))
    payload = yaml.safe_load(batch.read_text(encoding="utf-8"))
    payload["batch_execution"]["max_attempts"] = 2
    batch.write_text(
        yaml.safe_dump(payload, sort_keys=False),
        encoding="utf-8",
    )
    target = ("ses-02", "01", "applywarp")
    release_path = tmp_path / "release-orphan"
    orphan = None
    activity_path = None
    failed_once = False

    def first_worker(task):
        nonlocal orphan, activity_path, failed_once
        identity = (task["session"], task["run"], task["phase"])
        if identity != target or failed_once:
            return _write_run_outputs(task)
        failed_once = True
        argv = [
            sys.executable,
            "-c",
            (
                "import pathlib,sys,time\n"
                "path = pathlib.Path(sys.argv[1])\n"
                "while not path.exists():\n"
                "    time.sleep(0.02)\n"
            ),
            str(release_path),
        ]
        orphan = subprocess.Popen(argv, start_new_session=True)
        deadline = time.monotonic() + 2
        start_ticks = process_start_ticks(orphan.pid)
        while start_ticks is None and time.monotonic() < deadline:
            time.sleep(0.01)
            start_ticks = process_start_ticks(orphan.pid)
        assert start_ticks is not None
        plan = json.loads(
            batch.with_name("batch_preprocess_plan.json").read_text(
                encoding="utf-8"
            )
        )
        signature = task_signature(plan["plan_id"], task)
        activity_path = (
            batch.parent
            / "logs"
            / "batch_task_runtime"
            / "activity"
            / f"{signature}.json"
        )
        atomic_write_json(
            activity_path,
            {
                "schema_version": 1,
                "state": "running",
                "host": socket.gethostname(),
                "pid": orphan.pid,
                "process_group": orphan.pid,
                "start_ticks": start_ticks,
                "argv": argv,
                "cwd": None,
                "context": {
                    "plan_id": plan["plan_id"],
                    "task_id": task["task_id"],
                    "task_signature": signature,
                },
                "resource_request": task["resource_policy"],
            },
        )
        raise RuntimeError("synthetic coordinator loss during applywarp")

    first = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=first_worker,
        registration_worker=_write_registration,
    )
    assert first["valid"] is False
    assert orphan is not None and orphan.poll() is None
    assert activity_path is not None and activity_path.is_file()

    adoption_seen = threading.Event()

    def release_after_adoption():
        telemetry = batch.parent / "logs" / "batch_preprocess_telemetry.jsonl"
        deadline = time.monotonic() + 5
        while time.monotonic() < deadline:
            try:
                contents = telemetry.read_text(encoding="utf-8")
            except OSError:
                contents = ""
            if '"event": "orphan_command_adopted"' in contents:
                adoption_seen.set()
                break
            time.sleep(0.01)
        release_path.write_text("release\n", encoding="utf-8")

    release_thread = threading.Thread(target=release_after_adoption)
    release_thread.start()

    def resumed_worker(task):
        identity = (task["session"], task["run"], task["phase"])
        if identity == target:
            assert orphan.poll() is not None
        return _write_run_outputs(task)

    try:
        resumed = run_preprocess_sessions(
            batch,
            skip_prepare=True,
            retry_failed=True,
            system_resources=_system(),
            run_worker=resumed_worker,
            registration_worker=_write_registration,
        )
    finally:
        release_path.write_text("release\n", encoding="utf-8")
        release_thread.join(timeout=6)
        if orphan.poll() is None:
            orphan.terminate()
        orphan.wait(timeout=2)

    assert resumed["valid"] is True, resumed
    assert adoption_seen.is_set()
    target_task = next(
        task
        for task in resumed["tasks"]
        if task["task_id"]
        == "preprocess_func:sub-01:ses-02:run-01:applywarp"
    )
    assert target_task["result"]["adopted_orphan"]["pid"] == orphan.pid
    receipt = Path(target_task["result"]["receipt"])
    assert receipt.is_file()
    assert json.loads(receipt.read_text(encoding="utf-8"))["state"] == "completed"


def test_ordinary_run_failure_does_not_stop_independent_session(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 2, 1))
    completed = []

    def run_worker(task):
        if task["session"] == "ses-02" and task["run"] == "01":
            raise RuntimeError("synthetic ordinary failure")
        completed.append((task["session"], task["run"]))
        return _write_run_outputs(task)

    report = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=run_worker,
        registration_worker=_write_registration,
    )

    assert report["valid"] is False
    assert ("ses-02", "02") in completed
    assert ("ses-03", "01") in completed
    sessions = {item["session"]: item for item in report["sessions"]}
    assert sessions["ses-02"]["failed_runs"] == ["01"]
    assert sessions["ses-03"]["completed_runs"] == ["01"]


def test_registration_failure_does_not_block_later_volume_sessions(
    tmp_path: Path,
):
    batch = _batch(tmp_path, run_counts=(2, 1, 1))
    started = []

    def run_worker(task):
        if task["phase"] == "epi_ready":
            started.append((task["session"], task["run"]))
        return _write_run_outputs(task)

    def fail_registration(_task):
        raise RuntimeError("synthetic registration failure")

    report = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=run_worker,
        registration_worker=fail_registration,
    )

    assert report["valid"] is False
    assert set(started) == {
        ("ses-01", "01"),
        ("ses-01", "02"),
        ("ses-02", "01"),
        ("ses-03", "01"),
    }
    sessions = {item["session"]: item for item in report["sessions"]}
    assert sessions["ses-01"]["completed_runs"] == ["01", "02"]
    assert sessions["ses-02"]["completed_runs"] == ["01"]
    assert sessions["ses-03"]["completed_runs"] == ["01"]
    registration_tasks = [
        task
        for task in report["tasks"]
        if task["task_type"] in preprocess_batch_module.REGISTRATION_TASK_TYPES
    ]
    assert registration_tasks
    assert all(task["status"] == "failed" for task in registration_tasks)


def test_preparation_is_locked_bounded_and_releases_runs_incrementally(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(2, 1, 1))
    shutil.rmtree(batch.parent / "preproc")
    shutil.rmtree(tmp_path / "subjects")
    guard = threading.Lock()
    active = 0
    peak = 0
    lock_verified = threading.Event()
    run_started = threading.Event()
    later_started = threading.Event()

    def prepare_worker(task):
        nonlocal active, peak
        session = str(task["session"])
        with guard:
            active += 1
            peak = max(peak, active)
        try:
            if task["task_type"] == "prepare_shared_anatomy":
                competing = SubjectWorkdirLock(
                    batch.parent / ".batch_preprocess.lock",
                    plan_id="competing",
                    subject="sub-01",
                )
                try:
                    competing.acquire()
                except RuntimeError:
                    lock_verified.set()
                else:
                    competing.release()
                    raise AssertionError("preparation ran outside the subject lock")
            if (
                task["task_type"] == "prepare_session_fieldmap"
                and session != "ses-01"
            ):
                later_started.set()
                if not run_started.wait(timeout=2):
                    raise AssertionError("session-1 run did not overlap later prepare")
            return _write_prepare_outputs(task)
        finally:
            with guard:
                active -= 1

    def run_worker(task):
        if task["session"] == "ses-01":
            run_started.set()
        return _write_run_outputs(task)

    report = run_preprocess_sessions(
        batch,
        system_resources=_system(),
        prepare_worker=prepare_worker,
        run_worker=run_worker,
        registration_worker=_write_registration,
    )

    assert report["valid"] is True, report
    assert lock_verified.is_set()
    assert later_started.is_set()
    assert run_started.is_set()
    assert 1 <= peak <= 2
    prepare_tasks = [
        task
        for task in report["tasks"]
        if task["task_type"]
        in {
            "prepare_shared_anatomy",
            "freesurfer_prepare",
            "prepare_session_fieldmap",
        }
    ]
    assert prepare_tasks
    assert all(task["status"] == "completed" for task in prepare_tasks)


def test_preparation_workers_are_stateless_and_plan_precedes_bids(
    tmp_path: Path, monkeypatch
):
    batch = _batch(tmp_path, run_counts=(1, 1, 1))
    payload = yaml.safe_load(batch.read_text(encoding="utf-8"))
    for item in payload["sessions"]:
        config = PipelineConfig.from_file(Path(item["config"]))
        shutil.rmtree(Path(config.data["outputs"]["bids_dir"]))
        dcm_config = Path(config.data["conversion"]["dcm2bids_config"])
        dcm_config.parent.mkdir(parents=True, exist_ok=True)
        dcm_config.write_text("{}", encoding="utf-8")
    shutil.rmtree(batch.parent / "preproc")
    shutil.rmtree(tmp_path / "subjects")

    coordinator_thread = threading.get_ident()
    state_store_threads = []
    original_state_store_init = StateStore.__init__

    def tracked_state_store_init(self, *args, **kwargs):
        state_store_threads.append(threading.get_ident())
        original_state_store_init(self, *args, **kwargs)

    monkeypatch.setattr(StateStore, "__init__", tracked_state_store_init)

    fingerprinted = []

    def fake_toolchain_fingerprint(config, stage):
        session = config.data["selection"]["sessions"][0]
        fingerprinted.append((session, stage))
        return f"{session}:{stage}"

    monkeypatch.setattr(
        preprocess_batch_module,
        "_toolchain_fingerprint",
        fake_toolchain_fingerprint,
    )

    def no_op_stage(_context):
        return []

    monkeypatch.setattr(
        preprocess_batch_module,
        "PREPARE_INPUT_STAGES",
        tuple(
            (stage_name, no_op_stage)
            for stage_name, _ in preprocess_batch_module.PREPARE_INPUT_STAGES
        ),
    )

    def materialize(paths):
        for path in paths:
            _write_prepare_file(path)
        return paths

    def fake_shared_anatomy(context):
        return materialize(
            preprocess_batch_module.shared_anatomy_output_paths(context)
        )

    def fake_session_fieldmap(context):
        return materialize(
            preprocess_batch_module.session_fieldmap_output_paths(context)
        )

    def fake_freesurfer(context):
        return materialize(
            preprocess_batch_module._freesurfer_outputs(context.config)
        )

    monkeypatch.setattr(
        preprocess_batch_module,
        "prepare_shared_anatomy",
        fake_shared_anatomy,
    )
    monkeypatch.setattr(
        preprocess_batch_module,
        "prepare_session_fieldmap",
        fake_session_fieldmap,
    )
    monkeypatch.setattr(
        preprocess_batch_module,
        "freesurfer_prepare",
        fake_freesurfer,
    )

    report = run_preprocess_sessions(
        batch,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )

    assert report["valid"] is True, report
    assert state_store_threads
    assert set(state_store_threads) == {coordinator_thread}
    plan = json.loads(
        batch.with_name("batch_preprocess_plan.json").read_text(encoding="utf-8")
    )
    expected_fingerprints = {
        session: {
            stage: f"{session}:{stage}"
            for stage in preprocess_batch_module.ROLLING_TOOLCHAIN_STAGES
        }
        for session in ("ses-01", "ses-02", "ses-03")
    }
    assert plan["toolchain_fingerprints"] == expected_fingerprints
    assert set(fingerprinted) == {
        (session, stage)
        for session in expected_fingerprints
        for stage in preprocess_batch_module.ROLLING_TOOLCHAIN_STAGES
    }
    assert plan["toolchain_fingerprint"] == "ses-01:preprocess_func"
    run_tasks = [
        task
        for task in plan["tasks"]
        if task["task_type"] == "preprocess_run_epi"
    ]
    assert run_tasks
    assert all(not Path(task["bold"]).exists() for task in run_tasks)


def test_corrupt_preparation_output_is_quarantined_and_rebuilt(
    tmp_path: Path,
):
    batch = _batch(tmp_path, run_counts=(1, 1))
    corrupt = (
        batch.parent
        / "preproc"
        / "sub-01"
        / "ses-01"
        / "anat_fieldmap"
        / "T1_brain.nii.gz"
    )
    corrupt.write_bytes(b"truncated")
    prepared = []

    def prepare_worker(task):
        prepared.append(str(task["task_type"]))
        return _write_prepare_outputs(task)

    report = run_preprocess_sessions(
        batch,
        system_resources=_system(),
        prepare_worker=prepare_worker,
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )

    assert report["valid"] is True, report
    assert prepared == ["prepare_shared_anatomy"]
    assert list(corrupt.parent.glob("T1_brain.nii.gz.invalid-*"))
    assert nib.load(str(corrupt)).shape == (2, 2, 2)
    quarantine_reports = (
        batch.parent / "logs" / "prepare_quarantine"
    ).glob("prepare_shared_anatomy_*.json")
    assert list(quarantine_reports)


def test_completed_preparation_output_stats_drift_is_rebuilt(
    tmp_path: Path,
):
    batch = _batch(tmp_path, run_counts=(1, 1))
    first = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )
    assert first["valid"] is True, first
    changed = (
        batch.parent
        / "preproc"
        / "sub-01"
        / "ses-01"
        / "anat_fieldmap"
        / "T1_brain.nii.gz"
    )
    before = changed.stat()
    time.sleep(0.002)
    nib.save(
        nib.Nifti1Image(
            np.full((2, 2, 2), 2.0, dtype=np.float32),
            np.eye(4),
        ),
        changed,
    )
    after = changed.stat()
    assert (after.st_size, after.st_mtime_ns) != (
        before.st_size,
        before.st_mtime_ns,
    )
    prepared = []

    def prepare_worker(task):
        prepared.append(str(task["task_type"]))
        return _write_prepare_outputs(task)

    second = run_preprocess_sessions(
        batch,
        system_resources=_system(),
        prepare_worker=prepare_worker,
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )

    assert second["valid"] is True, second
    assert prepared == ["prepare_shared_anatomy"]
    assert list(changed.parent.glob("T1_brain.nii.gz.invalid-*"))


def test_freesurfer_brainmask_must_be_three_dimensional(
    tmp_path: Path,
):
    brainmask = tmp_path / "subjects" / "sub01" / "mri" / "brainmask.mgz"
    brainmask.parent.mkdir(parents=True)
    nib.save(
        nib.MGHImage(
            np.ones((4, 1, 1, 2), dtype=np.float32),
            np.eye(4),
        ),
        brainmask,
    )
    surfaces = [
        tmp_path / "subjects" / "sub01" / "surf" / name
        for name in ("lh.white", "rh.white")
    ]
    for surface in surfaces:
        _surface(surface)
    task = {
        "task_id": "freesurfer_prepare:sub-01",
        "task_type": "freesurfer_prepare",
        "expected_outputs": [brainmask, *surfaces],
    }

    with pytest.raises(ValueError, match="brainmask must be three-dimensional"):
        preprocess_batch_module._validate_preparation_outputs(task)


def test_dependency_only_failure_is_not_recorded_as_completed(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 1))

    def fail_registration(_task):
        raise RuntimeError("synthetic dependency failure")

    report = run_preprocess_sessions(
        batch,
        sessions=["ses-02"],
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=fail_registration,
    )

    assert report["valid"] is False
    assert report["dependency_only_sessions"] == ["ses-01"]
    state = StateStore(batch.parent / "ses-01" / "state.sqlite")
    try:
        runs = [
            row
            for row in state.status()
            if row["plan_id"] == report["plan_id"]
        ]
        assert len(runs) == 1
        assert runs[0]["status"] == "failed"
    finally:
        state.close()


def test_session_private_output_collisions_fail_preflight(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 1))
    payload = yaml.safe_load(batch.read_text(encoding="utf-8"))
    first = PipelineConfig.from_file(Path(payload["sessions"][0]["config"]))
    second_path = Path(payload["sessions"][1]["config"])
    second = yaml.safe_load(second_path.read_text(encoding="utf-8"))
    second["outputs"]["bids_dir"] = first.data["outputs"]["bids_dir"]
    second_path.write_text(
        yaml.safe_dump(second, sort_keys=False),
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="bids_dir must be session-private"):
        run_preprocess_sessions(
            batch,
            system_resources=_system(),
            run_worker=_write_run_outputs,
            registration_worker=_write_registration,
        )


def test_plan_drift_is_rejected_before_any_preparation(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 1, 1))
    initial = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )
    assert initial["valid"] is True
    payload = yaml.safe_load(batch.read_text(encoding="utf-8"))
    payload["batch_execution"]["max_run_workers"] = 3
    batch.write_text(
        yaml.safe_dump(payload, sort_keys=False),
        encoding="utf-8",
    )
    prepare_called = False

    def unexpected_prepare(_task):
        nonlocal prepare_called
        prepare_called = True
        raise AssertionError("plan drift reached preparation dispatch")

    with pytest.raises(ImmutablePlanError, match="disagrees"):
        run_preprocess_sessions(
            batch,
            system_resources=_system(),
            prepare_worker=unexpected_prepare,
            run_worker=_write_run_outputs,
            registration_worker=_write_registration,
        )

    assert not prepare_called


def test_toolchain_drift_is_rejected_before_execution(
    tmp_path: Path, monkeypatch
):
    batch = _batch(tmp_path, run_counts=(1, 1))
    generation = {"value": "initial"}

    def fake_toolchain_fingerprint(config, stage):
        session = config.data["selection"]["sessions"][0]
        return f"{generation['value']}:{session}:{stage}"

    monkeypatch.setattr(
        preprocess_batch_module,
        "_toolchain_fingerprint",
        fake_toolchain_fingerprint,
    )
    first = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )
    assert first["valid"] is True

    generation["value"] = "changed"
    executed = False

    def unexpected_worker(_task):
        nonlocal executed
        executed = True
        raise AssertionError("toolchain drift reached task execution")

    with pytest.raises(ImmutablePlanError, match="disagrees"):
        run_preprocess_sessions(
            batch,
            skip_prepare=True,
            system_resources=_system(),
            run_worker=unexpected_worker,
            registration_worker=unexpected_worker,
        )

    assert not executed


def test_changed_run_phase_invalidates_only_downstream_phases(
    tmp_path: Path,
):
    batch = _batch(tmp_path, run_counts=(1, 1))
    initial = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )
    assert initial["valid"] is True

    apply_task = next(
        task
        for task in initial["tasks"]
        if task["session"] == "ses-02"
        and task["run"] == "01"
        and task["phase"] == "applywarp"
    )
    downsample_task = next(
        task
        for task in initial["tasks"]
        if task["session"] == "ses-02"
        and task["run"] == "01"
        and task["phase"] == "downsample"
    )
    apply_output = Path(apply_task["result"]["outputs"][0])
    downsample_output = Path(downsample_task["result"]["outputs"][0])
    time.sleep(0.001)
    apply_output.touch()

    executed = []

    def resumed_worker(task):
        executed.append((task["session"], task["run"], task["phase"]))
        return _write_run_outputs(task)

    def unexpected_registration(_task):
        raise AssertionError("unchanged registration must not rerun")

    resumed = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=resumed_worker,
        registration_worker=unexpected_registration,
    )

    assert resumed["valid"] is True
    assert executed == [
        ("ses-02", "01", "applywarp"),
        ("ses-02", "01", "downsample"),
    ]
    assert list(
        apply_output.parent.glob(f"{apply_output.name}.invalid-*")
    )
    assert list(
        downsample_output.parent.glob(
            f"{downsample_output.name}.invalid-*"
        )
    )


def test_volatile_system_usage_does_not_change_frozen_plan(tmp_path: Path):
    batch = _batch(tmp_path, run_counts=(1, 1))
    initial = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )
    assert initial["valid"] is True
    initial_plan_id = initial["plan_id"]

    changed_usage = SystemResources(
        logical_cpus=8,
        affinity_cpus=8,
        host_memory_gb=128,
        host_available_memory_gb=88,
        cgroup_memory_limit_gb=None,
        cgroup_memory_current_gb=40,
        effective_available_memory_gb=88,
    )

    def unexpected(_task):
        raise AssertionError("completed task must not rerun")

    resumed = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=changed_usage,
        run_worker=unexpected,
        registration_worker=unexpected,
    )

    assert resumed["valid"] is True
    assert resumed["plan_id"] == initial_plan_id
    assert resumed["resources"]["system"]["host_available_memory_gb"] == 88


def test_new_run_tasks_skip_semantic_recovery_without_outputs(
    tmp_path: Path, monkeypatch
):
    batch = _batch(tmp_path, run_counts=(1,))

    def unexpected_validation(*_args, **_kwargs):
        raise AssertionError("missing outputs must skip semantic recovery")

    monkeypatch.setattr(
        preprocess_batch_module,
        "validate_preprocess_run_phase_outputs",
        unexpected_validation,
    )

    report = run_preprocess_sessions(
        batch,
        skip_prepare=True,
        system_resources=_system(),
        run_worker=_write_run_outputs,
        registration_worker=_write_registration,
    )

    assert report["valid"] is True
