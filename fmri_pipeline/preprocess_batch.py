"""Subject-level rolling preprocessing across chronologically ordered sessions."""

from __future__ import annotations

import json
import os
import shutil
import signal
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
    ResourceManager,
    ResourceRequest,
    SubjectWorkdirLock,
    SystemResources,
    TelemetryWriter,
    atomic_write_json,
    resolve_resource_limits,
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
    discover,
    freesurfer_prepare,
    generate_config,
    prepare_session_fieldmap,
    prepare_shared_anatomy,
    prepare_shared_registration,
    preprocess_run,
    preprocess_run_output_paths,
    registration_output_paths,
    session_fieldmap_output_paths,
    shared_anatomy_output_paths,
    validate_image_output,
    validate_config,
    validate_preprocess_run_outputs,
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
ACTIVE_TASK_TYPES = PREPARE_TASK_TYPES | {
    "preprocess_run",
    "prepare_shared_registration",
}
PREPARE_INPUT_STAGES = (
    ("discover", discover),
    ("generate_config", generate_config),
    ("validate_config", validate_config),
    ("convert_bids", convert_bids),
    ("bids_validate", bids_validate),
    ("dicom_bids_audit", dicom_bids_audit),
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
    system: SystemResources,
    resolved_execution: Mapping[str, object],
    cli_overrides: Mapping[str, object],
) -> Dict[str, object]:
    subject = str(payload["subject"])
    first_config = configs[PROTOCOL_REGISTRATION_SESSION]
    first_context = StageContext(first_config, None, None, "plan")
    anatomy_id = f"prepare_shared_anatomy:{subject}"
    freesurfer_id = f"freesurfer_prepare:{subject}"
    registration_id = f"prepare_shared_registration:{subject}"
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
            task_id = f"preprocess_func:{subject}:{session}:run-{run}"
            dependencies = [anatomy_id, fieldmap_id]
            if session != PROTOCOL_REGISTRATION_SESSION:
                dependencies.append(registration_id)
            run_task_ids[session].append(task_id)
            run_plan = {
                "run": run,
                "task_id": task_id,
                "bold": str(bold),
                "sidecar": str(sidecar),
                "outputs": [
                    str(path)
                    for path in preprocess_run_output_paths(context, run)
                ],
            }
            run_plans.append(run_plan)
            tasks.append(
                _task(
                    task_id,
                    "preprocess_run",
                    session=session,
                    dependencies=dependencies,
                    expected_outputs=preprocess_run_output_paths(context, run),
                    run=run,
                    bold=str(bold),
                    sidecar=str(sidecar),
                    critical=(
                        session == PROTOCOL_REGISTRATION_SESSION
                        and run == PROTOCOL_REGISTRATION_RUN
                    ),
                    resource_policy={
                        "run_tokens": 1,
                        "command_level_admission": True,
                    },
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
    tasks.append(
        _task(
            registration_id,
            "prepare_shared_registration",
            session=PROTOCOL_REGISTRATION_SESSION,
            dependencies=[
                f"preprocess_func:{subject}:"
                f"{PROTOCOL_REGISTRATION_SESSION}:"
                f"run-{PROTOCOL_REGISTRATION_RUN}",
                freesurfer_id,
            ],
            expected_outputs=registration_outputs,
        )
    )
    for session in requested:
        config = configs[session]
        report_path = (
            Path(config.data["outputs"]["qc_dir"])
            / "preprocess_func_execution.json"
        )
        tasks.append(
            _task(
                f"preprocess_func:{subject}:{session}",
                "finalize_preprocess_session",
                session=session,
                dependencies=[
                    *run_task_ids[session],
                    *(
                        [registration_id]
                        if session == PROTOCOL_REGISTRATION_SESSION
                        else []
                    ),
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
                "limits": asdict(limits),
                "system": asdict(system),
                "resolved_batch_execution": dict(resolved_execution),
                "cli_overrides": dict(cli_overrides),
            },
            "implementation_fingerprint": implementation_identity(),
            "toolchain_fingerprint": _toolchain_fingerprint(
                first_config, "preprocess_func"
            ),
            "policy": {
                "registration_before_later_sessions": True,
                "queue": "stable_chronological_round_robin",
                "failure": "fail_independent",
                "new_sessions_mutate_plan": False,
                "worker_state_writes": False,
            },
        },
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
            if task["task_type"] == "preprocess_run"
        ]
        self.registration_task = next(
            task
            for task in self.tasks.values()
            if task["task_type"] == "prepare_shared_registration"
        )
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
        self.registration_future: Optional[Future] = None
        self.registration_submitted = False
        self._initialize_state()

    def _state_session(self, task: Mapping[str, object]) -> str:
        if task["task_type"] == "prepare_shared_registration":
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
                if (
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
                elif task_type == "preprocess_run":
                    try:
                        validation = validate_preprocess_run_outputs(
                            self._context(session),
                            str(task["run"]),
                            Path(str(task["bold"])),
                        )
                    except BaseException as error:
                        store.set_task_status(
                            run_id, task_id, "stale", error=error
                        )
                        status = "stale"
                    else:
                        self.results[task_id] = {
                            "run": task["run"],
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
            elif status in {"interrupted", "stale"}:
                status = "pending"
            self.graph.set_status(task_id, status)
        self._recover_ready_prepare_outputs()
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
                try:
                    validation = _validate_preparation_outputs(task)
                except Exception as error:
                    self._quarantine_invalid_prepare(task, error)
                    continue
                self._set_ready_and_start(task)
                outputs = [Path(path) for path in task["expected_outputs"]]
                self._finish_task(
                    task,
                    {
                        "outputs": outputs,
                        "validation": {
                            **validation,
                            "recovered": True,
                        },
                        "recovered_existing_output": True,
                    },
                )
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

    def _quarantine_invalid_run(
        self,
        task: Mapping[str, object],
        error: BaseException,
    ) -> Optional[Path]:
        paths = [Path(value) for value in task["expected_outputs"]]
        existing = [path for path in paths if path.exists()]
        if not existing:
            return None
        run_dir = existing[0].parent
        quarantine = run_dir.with_name(
            f"{run_dir.name}.invalid-{int(time.time())}-{uuid.uuid4().hex[:8]}"
        )
        os.replace(str(run_dir), str(quarantine))
        atomic_write_json(
            quarantine / "validation_failure.json",
            {
                "task_id": task["task_id"],
                "error": f"{type(error).__name__}: {error}",
                "plan_id": self.plan_id,
            },
        )
        return quarantine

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
        runner = self.runners[session].child(
            Path(self.configs[session].data["outputs"]["logs_dir"])
            / "batch_prepare"
            / f"{task_type}.commands.jsonl",
            context={"task_id": task["task_id"]},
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
        return {
            **dict(result),
            "outputs": outputs,
            "validation": validation,
        }

    def _execute_run(self, task: Mapping[str, object]) -> Mapping[str, object]:
        if self._injected_run_worker is not None:
            return self._injected_run_worker(task)
        session = str(task["session"])
        run = str(task["run"])
        context = self._context(session)
        runner = self.runners[session].child(
            Path(context.outputs["logs_dir"])
            / "preprocess_func"
            / self.subject
            / session
            / f"run-{run}.commands.jsonl",
            context={"task_id": task["task_id"], "run": run},
        )
        if all(Path(path).exists() for path in task["expected_outputs"]):
            try:
                validation = validate_preprocess_run_outputs(
                    context, run, Path(str(task["bold"]))
                )
            except BaseException as error:
                self._quarantine_invalid_run(task, error)
            else:
                return {
                    "run": run,
                    "outputs": [Path(path) for path in task["expected_outputs"]],
                    "validation": validation,
                    "recovered_existing_output": True,
                    "duration_seconds": 0.0,
                    "command_log": str(runner.log_path),
                }
        return preprocess_run(
            context,
            run,
            Path(str(task["bold"])),
            runner=runner,
            validate_outputs=True,
        )

    def _run_worker(self, task: Mapping[str, object]) -> Mapping[str, object]:
        request = ResourceRequest(run=1, resource_class="run")
        with self.resources.acquire(
            request,
            owner=str(task["task_id"]),
            cancellation=self.cancellation,
        ):
            return self._execute_run(task)

    def _execute_registration(
        self, task: Mapping[str, object]
    ) -> Mapping[str, object]:
        if self._injected_registration_worker is not None:
            return self._injected_registration_worker(task)
        session = PROTOCOL_REGISTRATION_SESSION
        context = self._context(session)
        runner = self.runners[session].child(
            Path(context.outputs["logs_dir"])
            / "preprocess_func"
            / self.subject
            / session
            / "run-01.commands.jsonl",
            context={"task_id": task["task_id"], "run": "01"},
        )
        outputs = prepare_shared_registration(context, runner=runner)
        if not _paths_valid([str(path) for path in outputs]):
            raise ValueError("shared registration outputs are missing or empty")
        return {
            "outputs": outputs,
            "validation": {
                "valid": True,
                "outputs": [str(path) for path in outputs],
            },
        }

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

    def _submit_registration(
        self,
        executor: ThreadPoolExecutor,
    ) -> None:
        task = self.registration_task
        task_id = str(task["task_id"])
        if (
            self.registration_submitted
            or self.graph.status(task_id) != "ready"
            or self.cancellation.cancelled
        ):
            return
        self._set_ready_and_start(task)
        self.registration_future = executor.submit(
            self._execute_registration, task
        )
        self.registration_submitted = True

    def _dispatch_ready_runs(self, executor: ThreadPoolExecutor) -> None:
        if self.cancellation.cancelled:
            return
        self._enqueue_ready_runs()
        while len(self.active) < self.limits.max_run_workers:
            selected = self.queue.pop()
            if selected is None:
                break
            self.enqueued.discard(selected.task_id)
            task = self.tasks[selected.task_id]
            self._set_ready_and_start(task)
            future = executor.submit(self._run_worker, task)
            self.active[future] = task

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
            self.registration_task,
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
                and task["task_type"] == "preprocess_run"
            ]
            sessions.append(
                {
                    "session": session,
                    "requested": session in requested,
                    "completed_runs": [
                        task["run"]
                        for task in session_tasks
                        if task["status"] == "completed"
                    ],
                    "failed_runs": [
                        task["run"]
                        for task in session_tasks
                        if task["status"] == "failed"
                    ],
                    "blocked_runs": [
                        task["run"]
                        for task in session_tasks
                        if task["status"] == "blocked_dependency"
                    ],
                    "interrupted_runs": [
                        task["run"]
                        for task in session_tasks
                        if task["status"] == "interrupted"
                    ],
                }
            )
        return {
            "schema_version": 1,
            "batch": str(self.batch_path),
            "plan_id": self.plan_id,
            "subject": self.subject,
            "status": status,
            "valid": status == "completed",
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
            "resources": self.resources.snapshot(),
            "telemetry": {
                "path": str(self.telemetry.path),
                **self.telemetry.summary(),
            },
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
                if self.tasks[dependency]["task_type"] == "preprocess_run"
            ]
            statuses = [self.graph.status(value) for value in dependencies]
            config = self.configs[session]
            report_path = Path(task["expected_outputs"][0])
            run_reports = [
                self._task_report(self.tasks[dependency])
                for dependency in run_dependencies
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
                ),
                "registration_outputs": [
                    str(path)
                    for path in registration_output_paths(
                        self._context(PROTOCOL_REGISTRATION_SESSION)
                    )
                ],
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
                    for path in self.results[dependency]["outputs"]
                ]
                if session == PROTOCOL_REGISTRATION_SESSION:
                    outputs.extend(
                        Path(path)
                        for path in self.registration_task["expected_outputs"]
                    )
                outputs.append(report_path)
                store.finish_task(
                    run_id,
                    task_id,
                    outputs,
                    validation={"valid": True, "runs": len(run_dependencies)},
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
            self.registration_task,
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
                    max_workers=1,
                    thread_name_prefix="fmri-shared-registration",
                ) as prerequisite_executor, ThreadPoolExecutor(
                    max_workers=self.max_prepare_workers,
                    thread_name_prefix="fmri-session-prepare",
                ) as prepare_executor:
                    while True:
                        if self.cancellation.cancelled:
                            self._cancel_processes()
                        self._dispatch_ready_prepares(prepare_executor)
                        self._submit_registration(prerequisite_executor)
                        self._dispatch_ready_runs(run_executor)

                        pending_futures = set(self.active)
                        if self.registration_future is not None:
                            pending_futures.add(self.registration_future)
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
                            self._submit_registration(prerequisite_executor)
                            self._enqueue_ready_runs()
                            if (
                                self.registration_future is None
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
                            elif future is self.registration_future:
                                task = self.registration_task
                                self.registration_future = None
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
                        self._submit_registration(prerequisite_executor)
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
                requested_finalize = [
                    str(task["task_id"]) for task in self.finalize_tasks
                ]
                valid = all(
                    self.graph.status(task_id) == "completed"
                    for task_id in requested_finalize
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
            system=system,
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
