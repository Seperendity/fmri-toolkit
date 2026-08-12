"""Subject-level rolling preprocessing across chronologically ordered sessions."""

from __future__ import annotations

import json
import os
import signal
import socket
import threading
import time
import uuid
from concurrent.futures import (
    FIRST_COMPLETED,
    Future,
    ThreadPoolExecutor,
    wait,
)
from dataclasses import asdict
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import nibabel as nib
import numpy as np

from .batch import load_batch
from .batch_preflight import validate_batch_plan_artifacts
from .commands import CommandRunner
from .config import PipelineConfig
from .orchestrator import (
    _toolchain_fingerprint,
    runtime_environment,
    selected_stages,
)
from .plans import (
    ImmutablePlanError,
    directory_identity,
    file_identity,
    implementation_identity,
    seal_plan,
    task_signature,
    write_or_validate_plan,
)
from .protocol import (
    PROTOCOL_REGISTRATION_RUN,
    PROTOCOL_REGISTRATION_SESSION,
)
from .runtime import (
    DEFAULT_BATCH_EXECUTION,
    CancellationError,
    CancellationToken,
    ResourceLimits,
    ResourceLease,
    ResourceManager,
    ResourceRequest,
    SubjectWorkdirLock,
    SystemResources,
    TelemetryWriter,
    atomic_write_json,
    process_matches,
    resource_memory_contract,
    resolve_resource_limits,
    utc_now,
)
from .scheduler import (
    TERMINAL_TASK_STATES,
    DependencyTracker,
    QueueTask,
    RoundRobinRunQueue,
)
from .stages import (
    StageContext,
    bids_validate,
    convert_bids,
    dicom_bids_audit,
    downsampled_registration_output_paths,
    discover,
    freesurfer_prepare,
    generate_config,
    native_registration_output_paths,
    prepare_session_fieldmap,
    prepare_shared_anatomy,
    prepare_shared_registration,
    preprocess_run,
    preprocess_run_applywarp_output_paths,
    preprocess_run_downsample_output_paths,
    preprocess_run_epi_output_paths,
    preprocess_run_output_paths,
    registration_output_paths,
    session_fieldmap_output_paths,
    shared_anatomy_output_paths,
    validate_image_output,
    validate_config,
    validate_preprocess_run_phase_outputs,
)
from .state import StateStore


RunWorker = Callable[[Mapping[str, object]], Mapping[str, object]]
RegistrationWorker = Callable[[Mapping[str, object]], Mapping[str, object]]
PrepareWorker = Callable[[Mapping[str, object]], Mapping[str, object]]
PreparationStage = Tuple[str, Callable[[StageContext], List[Path]]]

PREPARE_TASK_TYPES = frozenset(
    {
        "prepare_shared_anatomy",
        "freesurfer_prepare",
        "prepare_session_fieldmap",
    }
)
RUN_PHASE_TASK_TYPES = frozenset(
    {
        "preprocess_run_epi",
        "preprocess_run_applywarp",
        "preprocess_run_downsample",
    }
)
REGISTRATION_TASK_TYPES = frozenset(
    {
        "prepare_native_registration",
        "prepare_downsampled_registration",
    }
)
ACTIVE_TASK_TYPES = (
    PREPARE_TASK_TYPES | RUN_PHASE_TASK_TYPES | REGISTRATION_TASK_TYPES
)
PREPARE_INPUT_STAGES = (
    ("discover", discover),
    ("generate_config", generate_config),
    ("validate_config", validate_config),
    ("convert_bids", convert_bids),
    ("bids_validate", bids_validate),
    ("dicom_bids_audit", dicom_bids_audit),
)
ROLLING_TOOLCHAIN_STAGES = (
    "convert_bids",
    "bids_validate",
    "anat_fieldmap",
    "freesurfer_prepare",
    "preprocess_func",
)


def _sidecar(path: Path) -> Path:
    name = (
        path.name[:-7] + ".json"
        if path.name.endswith(".nii.gz")
        else path.with_suffix(".json").name
    )
    return path.with_name(name)


def _session_number(label: str) -> int:
    return int(label.removeprefix("ses-"))


def normalize_sessions(
    payload: Mapping[str, object],
    sessions: Optional[Sequence[str]],
) -> Tuple[List[str], List[str], List[str]]:
    chronological = [str(item["session"]) for item in payload["sessions"]]
    if sessions is None:
        requested = list(chronological)
    else:
        normalized = []
        for value in sessions:
            token = str(value).strip()
            if token == "all":
                normalized = list(chronological)
                break
            token = token.removeprefix("ses-")
            if not token.isdigit() or int(token) < 1:
                raise ValueError(f"invalid session label: {value!r}")
            normalized.append(f"ses-{int(token):02d}")
        requested = sorted(set(normalized), key=_session_number)
    if not requested:
        raise ValueError("at least one preprocessing session must be selected")
    missing = [session for session in requested if session not in chronological]
    if missing:
        raise ValueError(
            "requested sessions are absent from the batch: " + ", ".join(missing)
        )
    dependency_only = []
    if (
        any(session != PROTOCOL_REGISTRATION_SESSION for session in requested)
        and PROTOCOL_REGISTRATION_SESSION not in requested
    ):
        dependency_only.append(PROTOCOL_REGISTRATION_SESSION)
    included = [
        session
        for session in chronological
        if session in requested or session in dependency_only
    ]
    return requested, dependency_only, included


def _config_map(
    payload: Mapping[str, object],
    included: Sequence[str],
) -> Dict[str, PipelineConfig]:
    items = {str(item["session"]): item for item in payload["sessions"]}
    configs = {}
    for session in included:
        config = PipelineConfig.from_file(Path(items[session]["config"]))
        config_subject = config.data["selection"]["subjects"][0]
        config_session = config.data["selection"]["sessions"][0]
        if config_subject != payload["subject"] or config_session != session:
            raise ValueError(
                f"batch session {session} points to config for "
                f"{config_subject}/{config_session}"
            )
        expected_runs = [str(run) for run in items[session]["runs"]]
        if config.data["selection"]["runs"] != expected_runs:
            raise ValueError(
                f"batch/config run selection drift for {session}: "
                f"{items[session]['runs']} != "
                f"{config.data['selection']['runs']}"
            )
        configs[session] = config
    return configs


def _validate_session_private_outputs(
    configs: Mapping[str, PipelineConfig],
) -> None:
    owners: Dict[Tuple[str, str], str] = {}
    for session in sorted(configs, key=_session_number):
        outputs = configs[session].data["outputs"]
        for key in ("bids_dir", "qc_dir", "logs_dir", "state_db"):
            path = Path(outputs[key]).expanduser().resolve()
            owner_key = (key, str(path))
            existing = owners.get(owner_key)
            if existing is not None:
                raise ValueError(
                    f"{key} must be session-private: {existing} and {session} "
                    f"both resolve to {path}"
                )
            owners[owner_key] = session


def _force_for_target(
    force_stage: Optional[str],
    target_stage: str,
) -> Optional[str]:
    if force_stage is None:
        return None
    return (
        force_stage
        if force_stage in selected_stages(target_stage)
        else None
    )


def _planned_bold(config: PipelineConfig, run: str) -> Path:
    """Return the deterministic BIDS output path without requiring conversion."""
    subject = config.data["selection"]["subjects"][0]
    session = config.data["selection"]["sessions"][0]
    task = config.data["selection"]["tasks"][0]
    return (
        Path(config.data["outputs"]["bids_dir"])
        / subject
        / session
        / "func"
        / f"{subject}_{session}_task-{task}_run-{run}_bold.nii.gz"
    )


def _freesurfer_outputs(config: PipelineConfig) -> List[Path]:
    subject = config.data["selection"]["subjects"][0]
    name = config.data["freesurfer"]["subject_mapping"].get(subject)
    if not name:
        return []
    root = Path(config.data["freesurfer"]["subjects_dir"]) / name
    return [
        root / "mri" / "brainmask.mgz",
        root / "surf" / "lh.white",
        root / "surf" / "rh.white",
    ]


def _task(
    task_id: str,
    task_type: str,
    *,
    session: Optional[str],
    dependencies: Sequence[str],
    expected_outputs: Iterable[Path],
    **values: object,
) -> Dict[str, object]:
    return {
        "task_id": task_id,
        "task_type": task_type,
        "session": session,
        "dependencies": list(dependencies),
        "expected_outputs": [str(path) for path in expected_outputs],
        **values,
    }


def build_preprocess_plan(
    *,
    batch_path: Path,
    payload: Mapping[str, object],
    configs: Mapping[str, PipelineConfig],
    requested: Sequence[str],
    dependency_only: Sequence[str],
    included: Sequence[str],
    limits: ResourceLimits,
    resolved_execution: Mapping[str, object],
    cli_overrides: Mapping[str, object],
) -> Dict[str, object]:
    subject = str(payload["subject"])
    first_config = configs[PROTOCOL_REGISTRATION_SESSION]
    first_context = StageContext(first_config, None, None, "plan")
    anatomy_id = f"prepare_shared_anatomy:{subject}"
    freesurfer_id = f"freesurfer_prepare:{subject}"
    native_registration_id = f"prepare_native_registration:{subject}"
    downsampled_registration_id = (
        f"prepare_downsampled_registration:{subject}"
    )
    tasks: List[Dict[str, object]] = [
        _task(
            anatomy_id,
            "prepare_shared_anatomy",
            session=PROTOCOL_REGISTRATION_SESSION,
            dependencies=[],
            expected_outputs=shared_anatomy_output_paths(first_context),
        ),
        _task(
            freesurfer_id,
            "freesurfer_prepare",
            session=PROTOCOL_REGISTRATION_SESSION,
            dependencies=[anatomy_id],
            expected_outputs=_freesurfer_outputs(first_config),
        ),
    ]
    session_plans = []
    batch_sessions = {
        str(item["session"]): item for item in payload["sessions"]
    }
    run_task_ids: Dict[str, List[str]] = {}
    for session in included:
        config = configs[session]
        batch_item = batch_sessions[session]
        source_dir = batch_item.get("source_dir")
        context = StageContext(config, None, None, "plan")
        fieldmap_id = f"prepare_session_fieldmap:{subject}:{session}"
        tasks.append(
            _task(
                fieldmap_id,
                "prepare_session_fieldmap",
                session=session,
                dependencies=[anatomy_id],
                expected_outputs=session_fieldmap_output_paths(context),
            )
        )
        selected_runs = list(config.data["selection"]["runs"])
        if session in dependency_only:
            selected_runs = [PROTOCOL_REGISTRATION_RUN]
        run_plans = []
        run_task_ids[session] = []
        for run in selected_runs:
            bold = _planned_bold(config, run)
            sidecar = _sidecar(bold)
            task_prefix = f"preprocess_func:{subject}:{session}:run-{run}"
            epi_id = f"{task_prefix}:epi_ready"
            applywarp_id = f"{task_prefix}:applywarp"
            downsample_id = f"{task_prefix}:downsample"
            run_outputs = preprocess_run_output_paths(context, run)
            is_registration_driver = (
                session == PROTOCOL_REGISTRATION_SESSION
                and run == PROTOCOL_REGISTRATION_RUN
            )
            run_task_ids[session].append(downsample_id)
            run_plan = {
                "run": run,
                "task_id": downsample_id,
                "task_ids": {
                    "epi_ready": epi_id,
                    "applywarp": applywarp_id,
                    "downsample": downsample_id,
                },
                "bold": str(bold),
                "sidecar": str(sidecar),
                "outputs": [str(path) for path in run_outputs],
            }
            run_plans.append(run_plan)
            phase_specs = (
                (
                    epi_id,
                    "preprocess_run_epi",
                    "epi_ready",
                    [anatomy_id, fieldmap_id],
                    preprocess_run_epi_output_paths(context, run),
                    {"run": 1, "resource_class": "cpu"},
                ),
                (
                    applywarp_id,
                    "preprocess_run_applywarp",
                    "applywarp",
                    [epi_id],
                    preprocess_run_applywarp_output_paths(context, run),
                    {
                        "run": 1,
                        "heavy": 1,
                        "io": 1,
                        "memory_gb": limits.applywarp_memory_gb,
                        "resource_class": "heavy",
                    },
                ),
                (
                    downsample_id,
                    "preprocess_run_downsample",
                    "downsample",
                    [applywarp_id],
                    preprocess_run_downsample_output_paths(context, run),
                    {
                        "run": 1,
                        "heavy": 1,
                        "io": 1,
                        "memory_gb": limits.mri_convert_memory_gb,
                        "resource_class": "io-heavy",
                    },
                ),
            )
            for (
                phase_id,
                task_type,
                phase,
                dependencies,
                phase_outputs,
                resource_policy,
            ) in phase_specs:
                tasks.append(
                    _task(
                        phase_id,
                        task_type,
                        session=session,
                        dependencies=dependencies,
                        expected_outputs=phase_outputs,
                        run=run,
                        phase=phase,
                        bold=str(bold),
                        sidecar=str(sidecar),
                        run_outputs=[str(path) for path in run_outputs],
                        critical=is_registration_driver,
                        resource_policy=resource_policy,
                    )
                )
        session_plans.append(
            {
                "session": session,
                "requested": session in requested,
                "dependency_only": session in dependency_only,
                "config": file_identity(Path(config.source)),
                "state_db": str(config.state_db),
                "runs": run_plans,
                "source": (
                    directory_identity(Path(str(source_dir)))
                    if source_dir
                    else None
                ),
                "run_manifest": file_identity(
                    config.session_workdir / "run_manifest.json"
                ),
                "anatomy_inputs": [
                    str(path)
                    for path in shared_anatomy_output_paths(context)
                ],
                "fieldmap_inputs": [
                    str(path)
                    for path in session_fieldmap_output_paths(context)
                ],
            }
        )

    registration_outputs = registration_output_paths(first_context)
    driver_prefix = (
        f"preprocess_func:{subject}:{PROTOCOL_REGISTRATION_SESSION}:"
        f"run-{PROTOCOL_REGISTRATION_RUN}"
    )
    tasks.extend(
        [
            _task(
                native_registration_id,
                "prepare_native_registration",
                session=PROTOCOL_REGISTRATION_SESSION,
                dependencies=[f"{driver_prefix}:epi_ready", freesurfer_id],
                expected_outputs=native_registration_output_paths(
                    first_context
                ),
                phase="native",
            ),
            _task(
                downsampled_registration_id,
                "prepare_downsampled_registration",
                session=PROTOCOL_REGISTRATION_SESSION,
                dependencies=[f"{driver_prefix}:downsample", freesurfer_id],
                expected_outputs=downsampled_registration_output_paths(
                    first_context
                ),
                phase="downsampled",
            ),
        ]
    )
    for session in requested:
        config = configs[session]
        report_path = (
            Path(config.data["outputs"]["qc_dir"])
            / "preprocess_func_execution.json"
        )
        registration_dependencies = (
            [native_registration_id, downsampled_registration_id]
            if session == PROTOCOL_REGISTRATION_SESSION
            else []
        )
        tasks.append(
            _task(
                f"preprocess_func:{subject}:{session}",
                "finalize_preprocess_session",
                session=session,
                dependencies=[
                    *run_task_ids[session],
                    *registration_dependencies,
                ],
                expected_outputs=[report_path],
            )
        )

    return seal_plan(
        kind="batch_preprocess",
        content={
            "batch": str(batch_path),
            "batch_fingerprint": file_identity(batch_path),
            "subject": subject,
            "chronological_session_order": [
                str(item["session"]) for item in payload["sessions"]
            ],
            "requested_sessions": list(requested),
            "dependency_only_sessions": list(dependency_only),
            "included_sessions": list(included),
            "sessions": session_plans,
            "tasks": tasks,
            "shared_output_ownership": {
                "anatomy": [
                    str(path)
                    for path in shared_anatomy_output_paths(first_context)
                ],
                "registration": [str(path) for path in registration_outputs],
            },
            "resources": {
                # Only requested policy belongs to the immutable plan identity.
                # Effective limits and resource observations are resolved again
                # for every coordinator launch and recorded in its report.
                # Including volatile values such as MemAvailable or
                # memory.current would make an otherwise identical plan
                # impossible to resume.
                "configured_batch_execution": dict(resolved_execution),
                "cli_overrides": dict(cli_overrides),
            },
            "implementation_fingerprint": implementation_identity(),
            "toolchain_fingerprint": _toolchain_fingerprint(
                first_config, "preprocess_func"
            ),
            "toolchain_fingerprints": {
                session: {
                    stage: _toolchain_fingerprint(configs[session], stage)
                    for stage in ROLLING_TOOLCHAIN_STAGES
                }
                for session in included
            },
            "policy": {
                "registration_blocks_later_volume_sessions": False,
                "registration_required_for_surface": True,
                "queue": "phase_aware_chronological_round_robin",
                "failure": "fail_independent",
                "new_sessions_mutate_plan": False,
                "worker_state_writes": False,
            },
        },
        schema_version=2,
    )


def _paths_valid(paths: Sequence[str]) -> bool:
    if not paths:
        return False
    for value in paths:
        path = Path(value)
        try:
            if not path.is_file() or path.stat().st_size <= 0:
                return False
        except OSError:
            return False
    return True


def _validate_surface_geometry(path: Path) -> Dict[str, object]:
    try:
        coordinates, faces = nib.freesurfer.io.read_geometry(str(path))
    except Exception as error:
        raise ValueError(
            f"cannot load FreeSurfer surface output {path}: {error}"
        ) from error
    coordinates = np.asarray(coordinates)
    faces = np.asarray(faces)
    if (
        coordinates.ndim != 2
        or coordinates.shape[1] != 3
        or coordinates.shape[0] < 3
        or not np.isfinite(coordinates).all()
    ):
        raise ValueError(f"invalid FreeSurfer coordinates: {path}")
    if (
        faces.ndim != 2
        or faces.shape[1] != 3
        or faces.shape[0] < 1
        or faces.min() < 0
        or faces.max() >= coordinates.shape[0]
    ):
        raise ValueError(f"invalid FreeSurfer faces: {path}")
    return {
        "path": str(path),
        "vertices": int(coordinates.shape[0]),
        "faces": int(faces.shape[0]),
        "finite": True,
    }


def _validate_preparation_outputs(
    task: Mapping[str, object],
) -> Dict[str, object]:
    task_type = str(task["task_type"])
    outputs = [Path(value) for value in task["expected_outputs"]]
    if not outputs:
        raise ValueError(f"preparation task has no outputs: {task['task_id']}")
    if task_type in {
        "prepare_shared_anatomy",
        "prepare_session_fieldmap",
    }:
        images = [validate_image_output(path) for path in outputs]
        shapes = [tuple(item["shape"]) for item in images]
        if any(len(shape) != 3 for shape in shapes):
            raise ValueError(
                f"preparation images must be three-dimensional: {task['task_id']}"
            )
        if len({shape for shape in shapes}) != 1:
            raise ValueError(
                f"preparation image shapes disagree: {task['task_id']}"
            )
        return {"valid": True, "artifact_type": task_type, "images": images}
    if task_type == "freesurfer_prepare":
        if len(outputs) != 3:
            raise ValueError("FreeSurfer preparation requires three outputs")
        brainmask = validate_image_output(outputs[0])
        if len(brainmask["shape"]) != 3:
            raise ValueError(
                f"FreeSurfer brainmask must be three-dimensional: {outputs[0]}"
            )
        surfaces = [
            _validate_surface_geometry(path) for path in outputs[1:]
        ]
        return {
            "valid": True,
            "artifact_type": task_type,
            "brainmask": brainmask,
            "surfaces": surfaces,
        }
    raise ValueError(f"unsupported preparation task: {task_type}")


class BatchPreprocessCoordinator:
    def __init__(
        self,
        *,
        batch_path: Path,
        plan: Mapping[str, object],
        configs: Mapping[str, PipelineConfig],
        limits: ResourceLimits,
        system_resources: SystemResources,
        subject_lock: SubjectWorkdirLock,
        max_prepare_workers: int,
        skip_prepare: bool,
        force_stage: Optional[str],
        sample_interval_seconds: float,
        max_attempts: int,
        fail_fast: bool,
        retry_failed: bool,
        prepare_worker: Optional[PrepareWorker] = None,
        run_worker: Optional[RunWorker] = None,
        registration_worker: Optional[RegistrationWorker] = None,
    ):
        self.batch_path = Path(batch_path)
        self.plan = dict(plan)
        self.plan_id = str(plan["plan_id"])
        self.subject = str(plan["subject"])
        self.configs = dict(configs)
        self.limits = limits
        self.system_resources = system_resources
        self.subject_lock = subject_lock
        self.max_prepare_workers = int(max_prepare_workers)
        self.skip_prepare = bool(skip_prepare)
        self.force_stage = force_stage
        self.max_attempts = int(max_attempts)
        self.fail_fast = bool(fail_fast)
        self.retry_failed = bool(retry_failed)
        if not self.subject_lock.held:
            raise RuntimeError("subject lock must be held before coordinator setup")
        if self.max_prepare_workers < 1:
            raise ValueError("max_prepare_workers must be at least one")
        if self.max_attempts < 1:
            raise ValueError("max_attempts must be at least one")
        self.cancellation = CancellationToken()
        self.resources = ResourceManager(limits)
        workdir = Path(self.batch_path).parent
        self.task_runtime_dir = workdir / "logs" / "batch_task_runtime"
        self.activity_dir = self.task_runtime_dir / "activity"
        self.receipt_dir = self.task_runtime_dir / "receipts"
        self.activity_dir.mkdir(parents=True, exist_ok=True)
        self.receipt_dir.mkdir(parents=True, exist_ok=True)
        self.telemetry = TelemetryWriter(
            workdir / "logs" / "batch_preprocess_telemetry.jsonl"
        )
        self.report_path = workdir / "batch_preprocess_report.json"
        self.compatibility_report_path = (
            workdir / "batch_run_preprocess_func.json"
        )
        self.tasks = {
            str(task["task_id"]): dict(task) for task in plan["tasks"]
        }
        self.task_order = [
            str(task["task_id"]) for task in plan["tasks"]
        ]
        self.prepare_tasks = [
            task
            for task in self.tasks.values()
            if task["task_type"] in PREPARE_TASK_TYPES
        ]
        self.run_tasks = [
            task
            for task in self.tasks.values()
            if task["task_type"] in RUN_PHASE_TASK_TYPES
        ]
        self.registration_tasks = [
            task
            for task in self.tasks.values()
            if task["task_type"] in REGISTRATION_TASK_TYPES
        ]
        self.finalize_tasks = [
            task
            for task in self.tasks.values()
            if task["task_type"] == "finalize_preprocess_session"
        ]
        self.stores: Dict[str, StateStore] = {}
        self.run_ids: Dict[str, str] = {}
        self.runners: Dict[str, CommandRunner] = {}
        for session in plan["included_sessions"]:
            config = self.configs[str(session)]
            self.stores[str(session)] = StateStore(config.state_db)
            self.runners[str(session)] = CommandRunner(
                Path(config.data["outputs"]["logs_dir"])
                / "batch_preprocess_commands.jsonl",
                env=runtime_environment(config),
                cancellation=self.cancellation,
                resources=self.resources,
                telemetry=self.telemetry,
                context={
                    "plan_id": self.plan_id,
                    "subject": self.subject,
                    "session": str(session),
                },
                sample_interval_seconds=sample_interval_seconds,
            )
        self._injected_prepare_worker = prepare_worker
        self._injected_run_worker = run_worker
        self._injected_registration_worker = registration_worker
        self.results: Dict[str, Dict[str, object]] = {}
        self.errors: Dict[str, str] = {}
        self.graph = DependencyTracker(
            {
                task_id: task["dependencies"]
                for task_id, task in self.tasks.items()
            }
        )
        self.queue = RoundRobinRunQueue(plan["included_sessions"])
        self.enqueued = set()
        self.active_prepare: Dict[Future, Dict[str, object]] = {}
        self.active: Dict[Future, Dict[str, object]] = {}
        self.active_registration: Dict[Future, Dict[str, object]] = {}
        try:
            self._initialize_state()
        except BaseException:
            if self.telemetry._thread.is_alive():
                self.telemetry.close()
            for store in self.stores.values():
                store.close()
            raise

    def _state_session(self, task: Mapping[str, object]) -> str:
        if task["task_type"] in REGISTRATION_TASK_TYPES:
            return PROTOCOL_REGISTRATION_SESSION
        session = task.get("session")
        if session is None:
            return PROTOCOL_REGISTRATION_SESSION
        return str(session)

    def _initialize_state(self) -> None:
        for session, store in self.stores.items():
            config = self.configs[session]
            run_id = (
                f"{self.subject}-{session}-preprocess-"
                f"{self.plan_id[:12]}"
            )
            self.run_ids[session] = store.create_run(
                Path(config.source),
                run_id=run_id,
                plan_id=self.plan_id,
            )
            store.recover_running_tasks(run_id=run_id)

        for task in self.tasks.values():
            session = self._state_session(task)
            store = self.stores[session]
            run_id = self.run_ids[session]
            signature = task_signature(self.plan_id, task)
            store.register_task(
                run_id,
                str(task["task_id"]),
                str(task["task_type"]),
                signature,
                plan_id=self.plan_id,
                dependencies=task["dependencies"],
            )

        invalidated_task_ids = set()
        for task in self.tasks.values():
            task_id = str(task["task_id"])
            task_type = str(task["task_type"])
            session = self._state_session(task)
            store = self.stores[session]
            run_id = self.run_ids[session]
            signature = task_signature(self.plan_id, task)
            record = store.task_record(run_id, task_id)
            status = str(record["status"])
            if status == "completed":
                if task_id in invalidated_task_ids:
                    error = RuntimeError("upstream task output changed")
                    self._mark_task_stale(task, store, run_id, error)
                    status = "stale"
                elif (
                    task_type in PREPARE_TASK_TYPES
                    and self._prepare_task_forced(task)
                ):
                    store.set_task_status(run_id, task_id, "stale")
                    status = "stale"
                elif (
                    task_type in PREPARE_TASK_TYPES
                    and not store.task_is_reusable(
                        run_id,
                        task_id,
                        signature,
                    )
                ):
                    error = RuntimeError(
                        "recorded preparation output stats changed"
                    )
                    quarantine = self._quarantine_invalid_prepare(task, error)
                    detail = (
                        f"{error}; quarantined: "
                        + ", ".join(str(path) for path in quarantine)
                        if quarantine
                        else str(error)
                    )
                    store.set_task_status(
                        run_id, task_id, "stale", error=detail
                    )
                    status = "stale"
                elif task_type in PREPARE_TASK_TYPES:
                    try:
                        validation = _validate_preparation_outputs(task)
                    except Exception as error:
                        quarantine = self._quarantine_invalid_prepare(
                            task, error
                        )
                        detail = (
                            f"{error}; quarantined: "
                            + ", ".join(str(path) for path in quarantine)
                            if quarantine
                            else str(error)
                        )
                        store.set_task_status(
                            run_id,
                            task_id,
                            "stale",
                            error=detail,
                        )
                        status = "stale"
                    else:
                        self.results[task_id] = {
                            "outputs": list(task["expected_outputs"]),
                            "validation": validation,
                            "recovered_existing_output": True,
                        }
                elif (
                    task_type in RUN_PHASE_TASK_TYPES
                    and not store.task_is_reusable(run_id, task_id, signature)
                ):
                    error = RuntimeError(
                        "recorded run phase output stats changed"
                    )
                    self._mark_task_stale(task, store, run_id, error)
                    invalidated_task_ids.update(
                        self._descendant_task_ids(task_id)
                    )
                    status = "stale"
                elif task_type in RUN_PHASE_TASK_TYPES:
                    try:
                        validation = validate_preprocess_run_phase_outputs(
                            self._context(session),
                            str(task["run"]),
                            Path(str(task["bold"])),
                            str(task["phase"]),
                        )
                    except BaseException as error:
                        self._mark_task_stale(task, store, run_id, error)
                        invalidated_task_ids.update(
                            self._descendant_task_ids(task_id)
                        )
                        status = "stale"
                    else:
                        self.results[task_id] = {
                            "run": task["run"],
                            "phase": task["phase"],
                            "outputs": list(task["expected_outputs"]),
                            "validation": validation,
                            "recovered_existing_output": True,
                        }
                elif task_type in REGISTRATION_TASK_TYPES:
                    if not store.task_is_reusable(
                        run_id, task_id, signature
                    ):
                        error = RuntimeError(
                            "recorded registration output stats changed"
                        )
                        self._mark_task_stale(task, store, run_id, error)
                        invalidated_task_ids.update(
                            self._descendant_task_ids(task_id)
                        )
                        status = "stale"
                    else:
                        try:
                            validation = self._validate_existing_task_outputs(
                                task
                            )
                        except BaseException as error:
                            self._mark_task_stale(
                                task, store, run_id, error
                            )
                            invalidated_task_ids.update(
                                self._descendant_task_ids(task_id)
                            )
                            status = "stale"
                        else:
                            self.results[task_id] = {
                                "phase": task["phase"],
                                "outputs": list(task["expected_outputs"]),
                                "validation": validation,
                                "recovered_existing_output": True,
                            }
                elif not _paths_valid(task["expected_outputs"]):
                    store.set_task_status(
                        run_id,
                        task_id,
                        "stale",
                        error="recorded outputs are missing or empty",
                    )
                    status = "stale"
            if status == "failed":
                attempt = int(record["attempt"] or 0)
                if self.retry_failed and attempt < self.max_attempts:
                    status = "pending"
                else:
                    self.errors[task_id] = str(record["error"] or "failed")
            elif status in {"interrupted", "stale", "blocked_dependency"}:
                status = "pending"
            self.graph.set_status(task_id, status)
        self._recover_ready_prepare_outputs()
        self._recover_ready_outputs(self.run_tasks)
        self._recover_ready_outputs(self.registration_tasks)
        self._fail_missing_prepares_if_skipped()
        self._sync_blocked_state()

    def _context(self, session: str) -> StageContext:
        return StageContext(
            self.configs[session],
            self.runners[session],
            None,
            self.run_ids.get(session, "batch-preprocess"),
            target_stage="preprocess_func",
            current_stage="preprocess_func",
        )

    def _task_signature(self, task: Mapping[str, object]) -> str:
        return task_signature(self.plan_id, task)

    def _activity_path(self, task: Mapping[str, object]) -> Path:
        return self.activity_dir / f"{self._task_signature(task)}.json"

    def _receipt_path(self, task: Mapping[str, object]) -> Path:
        return self.receipt_dir / f"{self._task_signature(task)}.json"

    def _receipt_matches(self, task: Mapping[str, object]) -> bool:
        path = self._receipt_path(task)
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            return False
        expected_outputs = [str(value) for value in task["expected_outputs"]]
        if (
            payload.get("schema_version") != 1
            or payload.get("state") != "completed"
            or payload.get("plan_id") != self.plan_id
            or payload.get("task_id") != task["task_id"]
            or payload.get("task_signature") != self._task_signature(task)
            or payload.get("outputs") != expected_outputs
        ):
            return False
        recorded_stats = payload.get("output_stats")
        if not isinstance(recorded_stats, list) or len(recorded_stats) != len(
            expected_outputs
        ):
            return False
        for output, recorded in zip(expected_outputs, recorded_stats):
            if not isinstance(recorded, Mapping):
                return False
            try:
                stat = Path(output).stat()
            except OSError:
                return False
            if (
                recorded.get("path") != output
                or recorded.get("size") != stat.st_size
                or recorded.get("mtime_ns") != stat.st_mtime_ns
            ):
                return False
        return True

    def _write_task_receipt(
        self,
        task: Mapping[str, object],
        result: Mapping[str, object],
    ) -> Path:
        outputs = [str(Path(value)) for value in result.get("outputs", [])]
        expected = [str(value) for value in task["expected_outputs"]]
        if outputs != expected:
            raise ValueError(
                f"receipt outputs disagree for {task['task_id']}"
            )
        output_stats = []
        for output in outputs:
            stat = Path(output).stat()
            output_stats.append(
                {
                    "path": output,
                    "size": stat.st_size,
                    "mtime_ns": stat.st_mtime_ns,
                }
            )
        path = self._receipt_path(task)
        atomic_write_json(
            path,
            {
                "schema_version": 1,
                "state": "completed",
                "plan_id": self.plan_id,
                "task_id": task["task_id"],
                "task_type": task["task_type"],
                "task_signature": self._task_signature(task),
                "session": task.get("session"),
                "run": task.get("run"),
                "phase": task.get("phase"),
                "outputs": outputs,
                "output_stats": output_stats,
                "completed_at": utc_now(),
            },
        )
        return path

    def _matching_live_activity(
        self, task: Mapping[str, object]
    ) -> Optional[Dict[str, object]]:
        path = self._activity_path(task)
        try:
            payload = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            return None
        context = payload.get("context")
        if (
            payload.get("schema_version") != 1
            or payload.get("state") != "running"
            or not isinstance(context, Mapping)
            or context.get("plan_id") != self.plan_id
            or context.get("task_id") != task["task_id"]
            or context.get("task_signature") != self._task_signature(task)
        ):
            return None
        host = str(payload.get("host") or "")
        if host != socket.gethostname():
            raise RuntimeError(
                f"task {task['task_id']} has a running command recorded "
                f"on another host: {host or 'unknown'}"
            )
        try:
            pid = int(payload["pid"])
            start_ticks = int(payload["start_ticks"])
        except (KeyError, TypeError, ValueError):
            return None
        argv = payload.get("argv")
        if argv is not None and not isinstance(argv, list):
            return None
        if not process_matches(pid, start_ticks, argv):
            return None
        return dict(payload)

    def _wait_for_orphan(
        self, task: Mapping[str, object]
    ) -> Optional[Dict[str, object]]:
        activity = self._matching_live_activity(task)
        if activity is None:
            return None
        pid = int(activity["pid"])
        start_ticks = int(activity["start_ticks"])
        argv = activity.get("argv")
        started = time.monotonic()
        self.telemetry.emit(
            {
                "event": "orphan_command_adopted",
                "plan_id": self.plan_id,
                "task_id": task["task_id"],
                "pid": pid,
                "argv": argv,
            }
        )
        while process_matches(pid, start_ticks, argv):
            if self.cancellation.wait(0.25):
                self.cancellation.check()
        adopted = {
            "pid": pid,
            "argv": argv,
            "wait_seconds": time.monotonic() - started,
        }
        self.telemetry.emit(
            {
                "event": "orphan_command_released",
                "plan_id": self.plan_id,
                "task_id": task["task_id"],
                **adopted,
            }
        )
        return adopted

    def _validate_existing_task_outputs(
        self, task: Mapping[str, object]
    ) -> Dict[str, object]:
        task_type = str(task["task_type"])
        if task_type in PREPARE_TASK_TYPES:
            return _validate_preparation_outputs(task)
        if task_type in RUN_PHASE_TASK_TYPES:
            return validate_preprocess_run_phase_outputs(
                self._context(str(task["session"])),
                str(task["run"]),
                Path(str(task["bold"])),
                str(task["phase"]),
            )
        if task_type in REGISTRATION_TASK_TYPES:
            if not _paths_valid(task["expected_outputs"]):
                raise ValueError(
                    f"registration outputs are incomplete: {task['task_id']}"
                )
            return {
                "valid": True,
                "phase": task.get("phase"),
                "outputs": list(task["expected_outputs"]),
            }
        raise ValueError(f"unsupported recoverable task: {task_type}")

    def _recover_ready_outputs(
        self,
        tasks: Sequence[Mapping[str, object]],
    ) -> None:
        progress = True
        while progress:
            progress = False
            for task in tasks:
                task_id = str(task["task_id"])
                if self.graph.status(task_id) != "ready":
                    continue
                if self._matching_live_activity(task) is not None:
                    continue
                # Semantic validation can stream entire compressed NIfTI files.
                # A new task has nothing to recover unless every expected output
                # already exists and is non-empty.
                if not _paths_valid(task["expected_outputs"]):
                    continue
                try:
                    validation = self._validate_existing_task_outputs(task)
                except Exception:
                    continue
                receipt_verified = self._receipt_matches(task)
                self._set_ready_and_start(task)
                result: Dict[str, object] = {
                    "outputs": [
                        Path(path) for path in task["expected_outputs"]
                    ],
                    "validation": {
                        **validation,
                        "recovered": True,
                        "receipt_verified": receipt_verified,
                    },
                    "recovered_existing_output": True,
                }
                if task.get("run") is not None:
                    result["run"] = task["run"]
                if task.get("phase") is not None:
                    result["phase"] = task["phase"]
                receipt = self._write_task_receipt(task, result)
                result["receipt"] = str(receipt)
                self._finish_task(task, result)
                progress = True

    @staticmethod
    def _prepare_target(task: Mapping[str, object]) -> str:
        task_type = str(task["task_type"])
        if task_type == "freesurfer_prepare":
            return "freesurfer_prepare"
        if task_type in PREPARE_TASK_TYPES:
            return "anat_fieldmap"
        raise ValueError(f"not a preparation task: {task_type}")

    def _prepare_task_forced(self, task: Mapping[str, object]) -> bool:
        target = self._prepare_target(task)
        return _force_for_target(self.force_stage, target) is not None

    @staticmethod
    def _prepare_priority(task: Mapping[str, object]) -> Tuple[int, int]:
        task_type = str(task["task_type"])
        session = str(task.get("session") or PROTOCOL_REGISTRATION_SESSION)
        if task_type == "prepare_shared_anatomy":
            return (0, 0)
        if (
            task_type == "prepare_session_fieldmap"
            and session == PROTOCOL_REGISTRATION_SESSION
        ):
            return (1, 0)
        if task_type == "freesurfer_prepare":
            return (2, 0)
        return (3, _session_number(session))

    def _descendant_task_ids(self, root_task_id: str) -> set:
        descendants = set()
        frontier = [str(root_task_id)]
        while frontier:
            current = frontier.pop()
            for candidate in self.tasks.values():
                candidate_id = str(candidate["task_id"])
                if candidate_id in descendants:
                    continue
                if current not in candidate["dependencies"]:
                    continue
                descendants.add(candidate_id)
                frontier.append(candidate_id)
        return descendants

    def _quarantine_invalid_task_outputs(
        self,
        task: Mapping[str, object],
        error: BaseException,
    ) -> List[Path]:
        token = f"{int(time.time())}-{uuid.uuid4().hex[:8]}"
        quarantined = []
        for value in task["expected_outputs"]:
            path = Path(value)
            if not path.is_file():
                continue
            destination = path.with_name(f"{path.name}.invalid-{token}")
            os.replace(str(path), str(destination))
            quarantined.append(destination)
        if quarantined:
            task_label = str(task["task_id"]).replace(":", "_")
            atomic_write_json(
                self.batch_path.parent
                / "logs"
                / "task_quarantine"
                / f"{task_label}.{token}.json",
                {
                    "task_id": task["task_id"],
                    "error": f"{type(error).__name__}: {error}",
                    "plan_id": self.plan_id,
                    "quarantined": [str(path) for path in quarantined],
                },
            )
        return quarantined

    def _mark_task_stale(
        self,
        task: Mapping[str, object],
        store: StateStore,
        run_id: str,
        error: BaseException,
    ) -> None:
        quarantined = self._quarantine_invalid_task_outputs(task, error)
        detail = (
            f"{error}; quarantined: "
            + ", ".join(str(path) for path in quarantined)
            if quarantined
            else str(error)
        )
        store.set_task_status(
            run_id,
            str(task["task_id"]),
            "stale",
            error=detail,
        )

    def _quarantine_invalid_prepare(
        self,
        task: Mapping[str, object],
        error: BaseException,
    ) -> List[Path]:
        token = f"{int(time.time())}-{uuid.uuid4().hex[:8]}"
        quarantined = []
        for value in task["expected_outputs"]:
            path = Path(value)
            if not path.is_file():
                continue
            destination = path.with_name(f"{path.name}.invalid-{token}")
            os.replace(str(path), str(destination))
            quarantined.append(destination)
        if quarantined:
            task_label = str(task["task_id"]).replace(":", "_")
            atomic_write_json(
                self.batch_path.parent
                / "logs"
                / "prepare_quarantine"
                / f"{task_label}.{token}.json",
                {
                    "task_id": task["task_id"],
                    "error": f"{type(error).__name__}: {error}",
                    "plan_id": self.plan_id,
                    "quarantined": [str(path) for path in quarantined],
                },
            )
        return quarantined

    def _recover_ready_prepare_outputs(self) -> None:
        progress = True
        while progress:
            progress = False
            for task in sorted(
                self.prepare_tasks,
                key=self._prepare_priority,
            ):
                task_id = str(task["task_id"])
                if (
                    self.graph.status(task_id) != "ready"
                    or self._prepare_task_forced(task)
                ):
                    continue
                if self._matching_live_activity(task) is not None:
                    continue
                try:
                    validation = _validate_preparation_outputs(task)
                except Exception as error:
                    self._quarantine_invalid_prepare(task, error)
                    continue
                self._set_ready_and_start(task)
                outputs = [Path(path) for path in task["expected_outputs"]]
                result: Dict[str, object] = {
                    "outputs": outputs,
                    "validation": {
                        **validation,
                        "recovered": True,
                        "receipt_verified": self._receipt_matches(task),
                    },
                    "recovered_existing_output": True,
                }
                receipt = self._write_task_receipt(task, result)
                result["receipt"] = str(receipt)
                self._finish_task(task, result)
                progress = True

    def _fail_missing_prepares_if_skipped(self) -> None:
        if not self.skip_prepare:
            return
        for task in self.prepare_tasks:
            task_id = str(task["task_id"])
            if self.graph.status(task_id) in TERMINAL_TASK_STATES:
                continue
            missing = [
                path
                for path in task["expected_outputs"]
                if not Path(path).is_file()
            ]
            error = FileNotFoundError(
                "skip-prepare requires existing outputs: " + ", ".join(missing)
            )
            session = self._state_session(task)
            self.stores[session].fail_task(
                self.run_ids[session], task_id, error
            )
            self.errors[task_id] = str(error)
            self.graph.set_status(task_id, "failed")

    @staticmethod
    def _preparation_stages(
        task_type: str, session: str
    ) -> List[PreparationStage]:
        if task_type == "prepare_shared_anatomy":
            return [
                *PREPARE_INPUT_STAGES,
                ("anat_fieldmap", prepare_shared_anatomy),
            ]
        if task_type == "prepare_session_fieldmap":
            stages = (
                []
                if session == PROTOCOL_REGISTRATION_SESSION
                else list(PREPARE_INPUT_STAGES)
            )
            return [
                *stages,
                ("anat_fieldmap", prepare_session_fieldmap),
            ]
        if task_type == "freesurfer_prepare":
            return [("freesurfer_prepare", freesurfer_prepare)]
        raise ValueError(f"unsupported preparation task: {task_type}")

    def _execute_prepare(
        self, task: Mapping[str, object]
    ) -> Mapping[str, object]:
        session = self._state_session(task)
        task_type = str(task["task_type"])
        target = self._prepare_target(task)
        signature = self._task_signature(task)
        runner = self.runners[session].child(
            Path(self.configs[session].data["outputs"]["logs_dir"])
            / "batch_prepare"
            / f"{task_type}.commands.jsonl",
            context={
                "task_id": task["task_id"],
                "task_signature": signature,
            },
            activity_path=self._activity_path(task),
        )
        run_id = (
            f"{self.subject}-{session}-prepare-"
            f"{self.plan_id[:12]}-{task_type}"
        )
        config = self.configs[session]
        config.validate_schema()
        config.assert_runnable(target)
        config.save(
            Path(config.data["outputs"]["qc_dir"])
            / f"resolved_pipeline.{run_id}.yaml"
        )
        context = StageContext(
            config,
            runner,
            None,
            run_id,
            target_stage=target,
            force_stage=_force_for_target(self.force_stage, target),
        )
        stages = self._preparation_stages(task_type, session)
        target_sequence = selected_stages(target)
        force_stage = context.force_stage
        cascade_rebuild = False
        if force_stage is not None:
            first_stage = stages[0][0]
            cascade_rebuild = (
                target_sequence.index(force_stage)
                < target_sequence.index(first_stage)
            )

        for stage_name, stage_function in stages:
            context.current_stage = stage_name
            context.rebuild_stage = (
                stage_name if cascade_rebuild else None
            )
            stage_function(context)
            if force_stage == stage_name:
                cascade_rebuild = True

        outputs = [Path(path) for path in task["expected_outputs"]]
        return {
            "outputs": outputs,
            "validation": {
                "valid": True,
                "target_stage": target,
                "stages": [stage_name for stage_name, _ in stages],
            },
            "prepare_run_id": run_id,
        }

    def _prepare_worker(
        self, task: Mapping[str, object]
    ) -> Mapping[str, object]:
        adopted = self._wait_for_orphan(task)
        if self._injected_prepare_worker is not None:
            result = self._injected_prepare_worker(task)
        else:
            result = self._execute_prepare(task)
        outputs = [Path(path) for path in result.get("outputs", [])]
        expected = [str(path) for path in task["expected_outputs"]]
        if [str(path) for path in outputs] != expected:
            raise ValueError(
                f"preparation outputs disagree for {task['task_id']}"
            )
        try:
            validation = _validate_preparation_outputs(task)
        except Exception as error:
            self._quarantine_invalid_prepare(task, error)
            raise ValueError(
                f"preparation outputs are invalid: {task['task_id']}"
            ) from error
        final_result: Dict[str, object] = {
            **dict(result),
            "outputs": outputs,
            "validation": validation,
        }
        if adopted is not None:
            final_result["adopted_orphan"] = adopted
        receipt = self._write_task_receipt(task, final_result)
        final_result["receipt"] = str(receipt)
        return final_result

    def _execute_run(self, task: Mapping[str, object]) -> Mapping[str, object]:
        if self._injected_run_worker is not None:
            result = self._injected_run_worker(task)
        else:
            session = str(task["session"])
            run = str(task["run"])
            context = self._context(session)
            signature = self._task_signature(task)
            runner = self.runners[session].child(
                Path(context.outputs["logs_dir"])
                / "preprocess_func"
                / self.subject
                / session
                / f"run-{run}.commands.jsonl",
                context={
                    "task_id": task["task_id"],
                    "task_signature": signature,
                    "run": run,
                    "phase": task["phase"],
                },
                command_level_admission=False,
                activity_path=self._activity_path(task),
            )
            result = preprocess_run(
                context,
                run,
                Path(str(task["bold"])),
                runner=runner,
                validate_outputs=True,
                phase=str(task["phase"]),
            )
        outputs = [Path(path) for path in result.get("outputs", [])]
        expected = [str(path) for path in task["expected_outputs"]]
        if [str(path) for path in outputs] != expected:
            raise ValueError(
                f"run phase outputs disagree for {task['task_id']}"
            )
        return {
            **dict(result),
            "outputs": outputs,
        }

    @staticmethod
    def _resource_request(
        task: Mapping[str, object],
    ) -> ResourceRequest:
        policy = dict(task.get("resource_policy") or {})
        return ResourceRequest(
            run=int(policy.get("run", 0)),
            heavy=int(policy.get("heavy", 0)),
            io=int(policy.get("io", 0)),
            memory_gb=float(policy.get("memory_gb", 0.0)),
            resource_class=str(
                policy.get("resource_class", "light")
            ),
        )

    def _run_worker(
        self,
        task: Mapping[str, object],
        lease: ResourceLease,
    ) -> Mapping[str, object]:
        try:
            adopted = self._wait_for_orphan(task)
            result = dict(self._execute_run(task))
            if adopted is not None:
                result["adopted_orphan"] = adopted
            receipt = self._write_task_receipt(task, result)
            result["receipt"] = str(receipt)
            return result
        finally:
            lease.release()

    def _execute_registration(
        self, task: Mapping[str, object]
    ) -> Mapping[str, object]:
        adopted = self._wait_for_orphan(task)
        if self._injected_registration_worker is not None:
            result = self._injected_registration_worker(task)
        else:
            session = PROTOCOL_REGISTRATION_SESSION
            context = self._context(session)
            signature = self._task_signature(task)
            runner = self.runners[session].child(
                Path(context.outputs["logs_dir"])
                / "preprocess_func"
                / self.subject
                / session
                / "run-01.commands.jsonl",
                context={
                    "task_id": task["task_id"],
                    "task_signature": signature,
                    "run": "01",
                    "phase": task["phase"],
                },
                activity_path=self._activity_path(task),
            )
            outputs = prepare_shared_registration(
                context,
                runner=runner,
                phase=str(task["phase"]),
            )
            result = {
                "outputs": outputs,
                "validation": {
                    "valid": True,
                    "phase": task["phase"],
                    "outputs": [str(path) for path in outputs],
                },
            }
        outputs = [Path(path) for path in result.get("outputs", [])]
        expected = [str(path) for path in task["expected_outputs"]]
        if [str(path) for path in outputs] != expected:
            raise ValueError(
                f"registration outputs disagree for {task['task_id']}"
            )
        if not _paths_valid(expected):
            raise ValueError("shared registration outputs are missing or empty")
        final_result: Dict[str, object] = {
            **dict(result),
            "outputs": outputs,
        }
        if adopted is not None:
            final_result["adopted_orphan"] = adopted
        receipt = self._write_task_receipt(task, final_result)
        final_result["receipt"] = str(receipt)
        return final_result

    def _set_ready_and_start(self, task: Mapping[str, object]) -> None:
        session = self._state_session(task)
        store = self.stores[session]
        run_id = self.run_ids[session]
        task_id = str(task["task_id"])
        record = store.task_record(run_id, task_id)
        if record["status"] != "ready":
            store.set_task_status(run_id, task_id, "ready")
        store.start_task(
            run_id,
            task_id,
            str(task["task_type"]),
            task_signature(self.plan_id, task),
        )
        self.graph.set_status(task_id, "running")

    def _enqueue_ready_runs(self) -> None:
        ready = []
        for task in self.run_tasks:
            task_id = str(task["task_id"])
            if (
                self.graph.status(task_id) == "ready"
                and task_id not in self.enqueued
                and all(active["task_id"] != task_id for active in self.active.values())
            ):
                ready.append(
                    QueueTask(
                        task_id=task_id,
                        session=str(task["session"]),
                        run=str(task["run"]),
                        dependencies=task["dependencies"],
                        critical=bool(task.get("critical")),
                    )
                )
                self.enqueued.add(task_id)
        self.queue.add(ready)

    def _dispatch_ready_prepares(
        self, executor: ThreadPoolExecutor
    ) -> None:
        if self.cancellation.cancelled:
            return
        self._recover_ready_prepare_outputs()
        for task in sorted(
            self.prepare_tasks,
            key=self._prepare_priority,
        ):
            if len(self.active_prepare) >= self.max_prepare_workers:
                break
            task_id = str(task["task_id"])
            if self.graph.status(task_id) != "ready":
                continue
            self._set_ready_and_start(task)
            future = executor.submit(self._prepare_worker, task)
            self.active_prepare[future] = task

    def _submit_registrations(
        self,
        executor: ThreadPoolExecutor,
    ) -> None:
        if self.cancellation.cancelled:
            return
        self._recover_ready_outputs(self.registration_tasks)
        for task in self.registration_tasks:
            task_id = str(task["task_id"])
            if self.graph.status(task_id) != "ready":
                continue
            self._set_ready_and_start(task)
            future = executor.submit(self._execute_registration, task)
            self.active_registration[future] = task

    def _dispatch_ready_runs(self, executor: ThreadPoolExecutor) -> None:
        if self.cancellation.cancelled:
            return
        self._recover_ready_outputs(self.run_tasks)
        self._enqueue_ready_runs()
        candidates = len(self.queue)
        examined = 0
        deferred: List[QueueTask] = []
        while (
            len(self.active) < self.limits.max_run_workers
            and examined < candidates
        ):
            selected = self.queue.pop()
            if selected is None:
                break
            examined += 1
            task = self.tasks[selected.task_id]
            lease = self.resources.try_acquire(
                self._resource_request(task),
                owner=selected.task_id,
            )
            if lease is None:
                deferred.append(selected)
                continue
            self.enqueued.discard(selected.task_id)
            self._set_ready_and_start(task)
            future = executor.submit(self._run_worker, task, lease)
            self.active[future] = task
        self.queue.add(deferred)

    def _finish_task(
        self,
        task: Mapping[str, object],
        result: Mapping[str, object],
    ) -> None:
        task_id = str(task["task_id"])
        session = self._state_session(task)
        outputs = [Path(path) for path in result.get("outputs", [])]
        validation = result.get("validation")
        self.stores[session].finish_task(
            self.run_ids[session],
            task_id,
            outputs,
            validation=(
                validation if isinstance(validation, Mapping) else None
            ),
        )
        self.results[task_id] = {
            **dict(result),
            "outputs": [str(path) for path in outputs],
        }
        self.graph.set_status(task_id, "completed")

    def _fail_task(
        self,
        task: Mapping[str, object],
        error: BaseException,
    ) -> None:
        task_id = str(task["task_id"])
        session = self._state_session(task)
        status = (
            "interrupted"
            if isinstance(error, CancellationError)
            or self.cancellation.cancelled
            else "failed"
        )
        self.stores[session].fail_task(
            self.run_ids[session],
            task_id,
            error,
            status=status,
        )
        self.errors[task_id] = f"{type(error).__name__}: {error}"
        self.graph.set_status(task_id, status)
        if self.fail_fast and status == "failed":
            self.cancellation.cancel(f"fail-fast after {task_id}")
            self._cancel_processes()

    def _sync_blocked_state(self) -> None:
        for task in [
            *self.prepare_tasks,
            *self.run_tasks,
            *self.registration_tasks,
            *self.finalize_tasks,
        ]:
            task_id = str(task["task_id"])
            if self.graph.status(task_id) != "blocked_dependency":
                continue
            session = self._state_session(task)
            store = self.stores[session]
            run_id = self.run_ids[session]
            record = store.task_record(run_id, task_id)
            if record["status"] != "blocked_dependency":
                reason = self.graph.wait_reason(task_id)
                store.fail_task(
                    run_id,
                    task_id,
                    RuntimeError(reason or "dependency failed"),
                    status="blocked_dependency",
                )
            self.errors.setdefault(task_id, "dependency failed")

    def _cancel_processes(self) -> None:
        self.resources.shutdown()
        for runner in self.runners.values():
            runner.cancel_all(self.cancellation.reason or "cancelled")

    def _task_report(self, task: Mapping[str, object]) -> Dict[str, object]:
        task_id = str(task["task_id"])
        return {
            "task_id": task_id,
            "task_type": task["task_type"],
            "session": task.get("session"),
            "run": task.get("run"),
            "phase": task.get("phase"),
            "status": self.graph.status(task_id),
            "dependencies": task["dependencies"],
            "wait_reason": self.graph.wait_reason(task_id),
            "result": self.results.get(task_id),
            "error": self.errors.get(task_id),
        }

    def _report(self, status: str) -> Dict[str, object]:
        task_reports = [
            self._task_report(self.tasks[task_id])
            for task_id in self.task_order
        ]
        requested = set(self.plan["requested_sessions"])
        sessions = []
        for session in self.plan["included_sessions"]:
            session_tasks = [
                task
                for task in task_reports
                if task["session"] == session
                and task["task_type"] in RUN_PHASE_TASK_TYPES
            ]
            run_statuses = {}
            for run in sorted(
                {str(task["run"]) for task in session_tasks},
                key=int,
            ):
                run_tasks = [
                    task for task in session_tasks if task["run"] == run
                ]
                downsample = next(
                    task
                    for task in run_tasks
                    if task["phase"] == "downsample"
                )
                states = {str(task["status"]) for task in run_tasks}
                if downsample["status"] == "completed":
                    run_statuses[run] = "completed"
                elif "failed" in states:
                    run_statuses[run] = "failed"
                elif "interrupted" in states:
                    run_statuses[run] = "interrupted"
                elif "blocked_dependency" in states:
                    run_statuses[run] = "blocked_dependency"
            sessions.append(
                {
                    "session": session,
                    "requested": session in requested,
                    "completed_runs": [
                        run for run, state in run_statuses.items()
                        if state == "completed"
                    ],
                    "failed_runs": [
                        run for run, state in run_statuses.items()
                        if state == "failed"
                    ],
                    "blocked_runs": [
                        run for run, state in run_statuses.items()
                        if state == "blocked_dependency"
                    ],
                    "interrupted_runs": [
                        run for run, state in run_statuses.items()
                        if state == "interrupted"
                    ],
                }
            )
        telemetry = {
            "path": str(self.telemetry.path),
            **self.telemetry.summary(),
        }
        resource_contract = resource_memory_contract(self.limits, telemetry)
        return {
            "schema_version": 2,
            "batch": str(self.batch_path),
            "plan_id": self.plan_id,
            "subject": self.subject,
            "status": status,
            "valid": status == "completed" and resource_contract["valid"],
            "requested_sessions": list(self.plan["requested_sessions"]),
            "dependency_only_sessions": list(
                self.plan["dependency_only_sessions"]
            ),
            "sessions": sessions,
            "tasks": task_reports,
            "preparation": [
                task
                for task in task_reports
                if task["task_type"] in PREPARE_TASK_TYPES
            ],
            "resources": {
                **self.resources.snapshot(),
                "system": asdict(self.system_resources),
            },
            "telemetry": telemetry,
            "resource_contract": resource_contract,
        }

    def _write_report(self, status: str) -> Dict[str, object]:
        report = self._report(status)
        atomic_write_json(self.report_path, report)
        atomic_write_json(self.compatibility_report_path, report)
        return report

    def _finalize_sessions(self) -> None:
        for task in self.finalize_tasks:
            task_id = str(task["task_id"])
            session = str(task["session"])
            dependencies = list(task["dependencies"])
            run_dependencies = [
                dependency
                for dependency in dependencies
                if self.tasks[dependency]["task_type"]
                == "preprocess_run_downsample"
            ]
            statuses = [self.graph.status(value) for value in dependencies]
            config = self.configs[session]
            report_path = Path(task["expected_outputs"][0])
            run_reports = [
                self._task_report(self.tasks[dependency])
                for dependency in run_dependencies
            ]
            registration_reports = [
                self._task_report(registration_task)
                for registration_task in self.registration_tasks
            ]
            registration_ready = all(
                item["status"] == "completed"
                for item in registration_reports
            )
            registration_outputs = [
                str(path)
                for registration_task in self.registration_tasks
                for path in registration_task["expected_outputs"]
            ]
            valid = all(status == "completed" for status in statuses)
            session_report = {
                "valid": valid,
                "plan_id": self.plan_id,
                "subject": self.subject,
                "session": session,
                "configured_max_parallel_runs": int(
                    config.data["preprocessing"]["max_parallel_runs"]
                ),
                "global_max_run_workers": self.limits.max_run_workers,
                "worker_count": min(
                    self.limits.max_run_workers, len(run_dependencies)
                ),
                "registration_reused": (
                    session != PROTOCOL_REGISTRATION_SESSION
                    and registration_ready
                ),
                "registration_ready": registration_ready,
                "registration_required_for_surface": True,
                "registration_tasks": registration_reports,
                "registration_outputs": registration_outputs,
                "runs": run_reports,
                "failures": {
                    str(item["run"]): item["error"]
                    for item in run_reports
                    if item["status"] != "completed"
                },
            }
            atomic_write_json(report_path, session_report)
            store = self.stores[session]
            if valid and self.graph.status(task_id) == "completed":
                # The aggregate was already committed under this plan. Rewriting
                # its deterministic report does not require a second attempt.
                continue
            run_id = self.run_ids[session]
            if valid:
                if self.graph.status(task_id) != "ready":
                    self.graph.set_status(task_id, "ready")
                self._set_ready_and_start(task)
                outputs = [
                    Path(path)
                    for dependency in run_dependencies
                    for path in self.tasks[dependency]["run_outputs"]
                ]
                if session == PROTOCOL_REGISTRATION_SESSION:
                    outputs.extend(
                        Path(path)
                        for registration_task in self.registration_tasks
                        for path in registration_task["expected_outputs"]
                    )
                outputs.append(report_path)
                store.finish_task(
                    run_id,
                    task_id,
                    outputs,
                    validation={
                        "valid": True,
                        "runs": len(run_dependencies),
                        "registration_ready": registration_ready,
                    },
                )
                self.results[task_id] = {
                    "outputs": [str(path) for path in outputs],
                    "validation": {"valid": True},
                }
                self.graph.set_status(task_id, "completed")
            else:
                self.graph.set_status(task_id, "blocked_dependency")
                store.fail_task(
                    run_id,
                    task_id,
                    RuntimeError("one or more planned runs did not complete"),
                    status="blocked_dependency",
                )
                self.errors[task_id] = (
                    "one or more planned runs did not complete"
                )

    def _mark_unstarted_interrupted(self) -> None:
        for task in [
            *self.prepare_tasks,
            *self.run_tasks,
            *self.registration_tasks,
        ]:
            task_id = str(task["task_id"])
            if self.graph.status(task_id) in TERMINAL_TASK_STATES:
                continue
            session = self._state_session(task)
            self.stores[session].fail_task(
                self.run_ids[session],
                task_id,
                CancellationError(self.cancellation.reason or "cancelled"),
                status="interrupted",
            )
            self.graph.set_status(task_id, "interrupted")
            self.errors[task_id] = self.cancellation.reason or "cancelled"

    def run(self) -> Dict[str, object]:
        previous_handlers = {}

        def handle_signal(signum, _frame):
            self.cancellation.cancel(f"received signal {signum}")

        if threading.current_thread() is threading.main_thread():
            for signum in (signal.SIGINT, signal.SIGTERM):
                previous_handlers[signum] = signal.getsignal(signum)
                signal.signal(signum, handle_signal)

        report: Optional[Dict[str, object]] = None
        try:
            with self.subject_lock:
                with ThreadPoolExecutor(
                    max_workers=self.limits.max_run_workers,
                    thread_name_prefix="fmri-cross-session-run",
                ) as run_executor, ThreadPoolExecutor(
                    max_workers=max(1, len(self.registration_tasks)),
                    thread_name_prefix="fmri-shared-registration",
                ) as prerequisite_executor, ThreadPoolExecutor(
                    max_workers=self.max_prepare_workers,
                    thread_name_prefix="fmri-session-prepare",
                ) as prepare_executor:
                    while True:
                        if self.cancellation.cancelled:
                            self._cancel_processes()
                        self._dispatch_ready_prepares(prepare_executor)
                        self._submit_registrations(prerequisite_executor)
                        self._dispatch_ready_runs(run_executor)

                        pending_futures = set(self.active)
                        pending_futures.update(self.active_registration)
                        pending_futures.update(self.active_prepare)
                        if not pending_futures:
                            self._sync_blocked_state()
                            unfinished = [
                                task_id
                                for task_id, task in self.tasks.items()
                                if task["task_type"] in ACTIVE_TASK_TYPES
                                and self.graph.status(task_id)
                                not in TERMINAL_TASK_STATES
                            ]
                            if not unfinished:
                                break
                            if self.cancellation.cancelled:
                                self._mark_unstarted_interrupted()
                                break
                            # Refresh once after dependency changes before
                            # diagnosing an impossible scheduler state.
                            self._dispatch_ready_prepares(prepare_executor)
                            self._submit_registrations(prerequisite_executor)
                            self._enqueue_ready_runs()
                            if (
                                not self.active_registration
                                and not self.active_prepare
                                and len(self.queue) == 0
                            ):
                                for task_id in unfinished:
                                    task = self.tasks[task_id]
                                    session = self._state_session(task)
                                    self.stores[session].fail_task(
                                        self.run_ids[session],
                                        task_id,
                                        RuntimeError(
                                            self.graph.wait_reason(task_id)
                                            or "task cannot become ready"
                                        ),
                                        status="blocked_dependency",
                                    )
                                    self.graph.set_status(
                                        task_id, "blocked_dependency"
                                    )
                                break
                            continue

                        done, _ = wait(
                            pending_futures,
                            timeout=0.25,
                            return_when=FIRST_COMPLETED,
                        )
                        if not done:
                            self._write_report(
                                "cancelling"
                                if self.cancellation.cancelled
                                else "running"
                            )
                            continue
                        for future in done:
                            if future in self.active_prepare:
                                task = self.active_prepare.pop(future)
                            elif future in self.active_registration:
                                task = self.active_registration.pop(future)
                            else:
                                task = self.active.pop(future)
                            try:
                                result = future.result()
                            except BaseException as error:
                                self._fail_task(task, error)
                            else:
                                self._finish_task(task, result)
                        self._sync_blocked_state()
                        # Refill known free run slots before synchronous report IO.
                        self._dispatch_ready_prepares(prepare_executor)
                        self._submit_registrations(prerequisite_executor)
                        self._dispatch_ready_runs(run_executor)
                        self._write_report(
                            "cancelling"
                            if self.cancellation.cancelled
                            else "running"
                        )

                if self.cancellation.cancelled:
                    self._mark_unstarted_interrupted()
                self._sync_blocked_state()
                self._finalize_sessions()
                required_task_ids = [
                    str(task["task_id"]) for task in self.finalize_tasks
                ]
                required_task_ids.extend(
                    str(task["task_id"])
                    for task in self.registration_tasks
                )
                valid = all(
                    self.graph.status(task_id) == "completed"
                    for task_id in required_task_ids
                )
                status = (
                    "interrupted"
                    if self.cancellation.cancelled
                    else "completed"
                    if valid
                    else "failed"
                )
                for session, store in self.stores.items():
                    if session in self.plan["requested_sessions"]:
                        session_task_ids = [
                            str(task["task_id"])
                            for task in self.finalize_tasks
                            if task["session"] == session
                        ]
                    else:
                        session_task_ids = [
                            str(task["task_id"])
                            for task in self.tasks.values()
                            if (
                                self._state_session(task) == session
                                and str(task["task_type"])
                                in ACTIVE_TASK_TYPES
                            )
                        ]
                    session_complete = bool(session_task_ids) and all(
                        self.graph.status(task_id) == "completed"
                        for task_id in session_task_ids
                    )
                    store.set_run_status(
                        self.run_ids[session],
                        "completed" if session_complete else status,
                    )
                self.telemetry.close()
                report = self._write_report(status)
                return report
        finally:
            if self.telemetry._thread.is_alive():
                self.telemetry.close()
            if report is None:
                try:
                    self._write_report(
                        "interrupted"
                        if self.cancellation.cancelled
                        else "failed"
                    )
                except BaseException:
                    pass
            for store in self.stores.values():
                store.close()
            for signum, handler in previous_handlers.items():
                signal.signal(signum, handler)


def run_preprocess_sessions(
    batch: Path,
    *,
    sessions: Optional[Sequence[str]] = None,
    max_run_workers: Optional[int] = None,
    max_heavy_workers: Optional[int] = None,
    max_io_workers: Optional[int] = None,
    memory_budget_gb: Optional[float] = None,
    memory_reserve_gb: Optional[float] = None,
    applywarp_memory_gb: Optional[float] = None,
    mri_convert_memory_gb: Optional[float] = None,
    fail_fast: bool = False,
    retry_failed: bool = False,
    skip_prepare: bool = False,
    force_stage: Optional[str] = None,
    system_resources: Optional[SystemResources] = None,
    prepare_worker: Optional[PrepareWorker] = None,
    run_worker: Optional[RunWorker] = None,
    registration_worker: Optional[RegistrationWorker] = None,
) -> Dict[str, object]:
    batch_path = Path(batch).expanduser().resolve()
    payload = load_batch(batch_path)
    validate_batch_plan_artifacts(batch_path, payload)
    if payload.get("review", {}).get("session_order") != "confirmed":
        raise ValueError(
            "batch session order is not confirmed; run confirm-batch first"
        )
    requested, dependency_only, included = normalize_sessions(payload, sessions)
    configs = _config_map(payload, included)
    _validate_session_private_outputs(configs)
    resolved_execution = dict(DEFAULT_BATCH_EXECUTION)
    resolved_execution.update(payload.get("batch_execution") or {})
    overrides = {
        key: value
        for key, value in {
            "max_run_workers": max_run_workers,
            "max_heavy_workers": max_heavy_workers,
            "max_io_workers": max_io_workers,
            "memory_budget_gb": memory_budget_gb,
            "memory_reserve_gb": memory_reserve_gb,
            "applywarp_memory_gb": applywarp_memory_gb,
            "mri_convert_memory_gb": mri_convert_memory_gb,
        }.items()
        if value is not None
    }
    resolved_execution.update(overrides)
    limits, system = resolve_resource_limits(
        resolved_execution, system=system_resources
    )
    max_prepare_workers = int(resolved_execution["max_session_prepare_workers"])
    if max_prepare_workers < 1:
        raise ValueError("max_session_prepare_workers must be at least one")
    plan_path = batch_path.with_name("batch_preprocess_plan.json")
    subject_lock = SubjectWorkdirLock(
        batch_path.parent / ".batch_preprocess.lock",
        plan_id="planning",
        subject=str(payload["subject"]),
    )
    with subject_lock:
        if plan_path.exists() and force_stage is not None:
            raise ImmutablePlanError(
                "cannot force preparation stages under an existing frozen plan"
            )
        plan_candidate = build_preprocess_plan(
            batch_path=batch_path,
            payload=payload,
            configs=configs,
            requested=requested,
            dependency_only=dependency_only,
            included=included,
            limits=limits,
            resolved_execution=resolved_execution,
            cli_overrides=overrides,
        )
        plan = write_or_validate_plan(plan_path, plan_candidate)
        subject_lock.update_plan_id(str(plan["plan_id"]))
        coordinator = BatchPreprocessCoordinator(
            batch_path=batch_path,
            plan=plan,
            configs=configs,
            limits=limits,
            system_resources=system,
            subject_lock=subject_lock,
            max_prepare_workers=max_prepare_workers,
            skip_prepare=skip_prepare,
            force_stage=force_stage,
            sample_interval_seconds=float(
                resolved_execution["resource_sample_interval_seconds"]
            ),
            max_attempts=int(resolved_execution["max_attempts"]),
            fail_fast=fail_fast,
            retry_failed=retry_failed,
            prepare_worker=prepare_worker,
            run_worker=run_worker,
            registration_worker=registration_worker,
        )
        return coordinator.run()
