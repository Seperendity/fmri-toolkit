"""Public ``fmri-agent`` command-line interface."""

from __future__ import annotations

import argparse
import copy
import json
import re
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path
from typing import List, Optional

from .glm.cross_session import (
    EXPERIMENT_PROFILES,
    GENERIC_PROFILE,
    experiment_summary,
    load_experiment_design,
    validate_surface_inputs,
)
from .glm.cross_session_runner import (
    CrossSessionOutputLockError,
    run_experiment as run_cross_session_experiment,
    validate_mask_inputs,
)
import numpy as np

from .batch import (
    attach_designs,
    build_batch_plan,
    confirm_batch,
    discover_session_directories,
    load_batch,
    run_batch,
    session_candidate,
)
from .bids_resolver import BidsResolver
from .commands import CommandRunner
from .config import ConfigError, PipelineConfig
from .design import (
    load_design_runs,
    trial_keep_mask,
    validate_design_alignment,
)
from .discovery import build_sample_plan, discover_dicom, manifest_payload
from .orchestrator import (
    STAGES,
    Orchestrator,
    dry_run,
    runtime_environment,
    tool_environment,
)
from .plans import (
    file_identity,
    implementation_identity,
    seal_plan,
    write_versioned_plan,
)
from .preprocess_batch import run_preprocess_sessions
from .qc import write_preprocessing_qc_report
from .qc.batch_judge import judge_batch
from .qc.decision import ANOMALY_Z_THRESHOLD
from .qc.judge import judge_session
from .qc.review import (
    export_annotations_csv,
    export_records_csv,
    label_runs,
    review_status,
    write_review_html,
)
from .reference_validation import validate_preprocessing_reference
from .runtime import DEFAULT_BATCH_EXECUTION, atomic_write_json
from .stages import StageContext, preprocess_func, validate_design
from .state import StateStore


def _json_dump(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)


def _plan(args: argparse.Namespace) -> int:
    workdir = Path(args.workdir).expanduser().resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    runner = CommandRunner(
        workdir / "logs" / "plan_commands.jsonl", env=tool_environment()
    )
    series = discover_dicom(args.data, workdir / "discovery" / "series_json", runner)
    config = build_sample_plan(
        source_root=args.data,
        workdir=workdir,
        subject=args.subject,
        session=args.session,
        design_path=args.design,
        series=series,
        selected_runs=args.runs,
        dataset_id=args.dataset_id,
        authors=args.author,
        freesurfer_subject=args.freesurfer_subject,
        external_t1=args.external_t1,
        slice_timing_file=args.slice_timing_file,
    )
    config_path = workdir / "pipeline.yaml"
    config.save(config_path)
    _json_dump(
        workdir / "run_manifest.json",
        manifest_payload(series, config.data["selection"]["runs"]),
    )
    target = "preprocess_func" if config.design_pending else "validate_design"
    _json_dump(workdir / "dry_run.json", dry_run(config, target))
    print(config_path)
    unresolved = config.unresolved_parameters()
    if unresolved:
        print("Unresolved parameters:")
        for pointer, state in unresolved:
            print(f"  {pointer}: {state}")
    return 0


def _plan_batch(args: argparse.Namespace) -> int:
    workdir = Path(args.workdir).expanduser().resolve()
    workdir.mkdir(parents=True, exist_ok=True)
    runner = CommandRunner(
        workdir / "logs" / "batch_plan_commands.jsonl", env=tool_environment()
    )
    candidates = []
    for index, source in enumerate(
        discover_session_directories(Path(args.data_root)), start=1
    ):
        probe = workdir / "discovery" / f"candidate-{index:03d}"
        series = discover_dicom(source, probe, runner)
        candidates.append(session_candidate(source, series))
    batch_path = build_batch_plan(
        data_root=Path(args.data_root),
        workdir=workdir,
        subject=args.subject,
        candidates=candidates,
        design_root=Path(args.design_root) if args.design_root else None,
        selected_runs=args.runs,
        dataset_id=args.dataset_id,
        authors=args.author,
        freesurfer_subject=args.freesurfer_subject,
        anatomy_session=args.anatomy_session,
        external_t1=Path(args.external_t1) if args.external_t1 else None,
        slice_timing_file=(
            Path(args.slice_timing_file) if args.slice_timing_file else None
        ),
    )
    print(batch_path)
    print(batch_path.with_name("batch_manifest.tsv"))
    return 0


def _confirm_batch(args: argparse.Namespace) -> int:
    print(
        json.dumps(
            confirm_batch(Path(args.batch), args.reviewer),
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def _attach_design(args: argparse.Namespace) -> int:
    result = attach_designs(Path(args.batch), Path(args.design_root))
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return 0 if not result["missing_sessions"] and not result["rejected"] else 2


def _run_batch(args: argparse.Namespace) -> int:
    sessions = (
        None
        if args.sessions.strip().lower() == "all"
        else _parse_glm_session_labels(args.sessions)
    )
    report = run_batch(
        Path(args.batch),
        args.stage,
        continue_on_error=args.continue_on_error,
        force_stage=args.force,
        sessions=sessions,
        start_stage=args.from_stage,
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report["valid"] else 2


def _run_preprocess_sessions(args: argparse.Namespace) -> int:
    sessions = (
        None
        if args.sessions.strip().lower() == "all"
        else _parse_glm_session_labels(args.sessions)
    )
    report = run_preprocess_sessions(
        Path(args.batch),
        sessions=sessions,
        max_run_workers=args.max_run_workers,
        max_heavy_workers=args.max_heavy_workers,
        max_io_workers=args.max_io_workers,
        memory_budget_gb=args.memory_budget_gb,
        memory_reserve_gb=args.memory_reserve_gb,
        applywarp_memory_gb=args.applywarp_memory_gb,
        mri_convert_memory_gb=args.mri_convert_memory_gb,
        fail_fast=args.fail_fast,
        retry_failed=args.retry_failed,
        skip_prepare=args.skip_prepare,
        force_stage=args.force,
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report["valid"] else 2


def _validate(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    config.assert_runnable(args.stage)
    print(f"Configuration is valid and runnable through {args.stage}.")
    return 0


def _config_with_auto_runs(
    config: PipelineConfig,
    planned_runs: Optional[List[str]] = None,
) -> PipelineConfig:
    subject = config.data["selection"]["subjects"][0]
    session = config.data["selection"]["sessions"][0]
    task = config.data["selection"]["tasks"][0]
    session_dir = Path(config.data["outputs"]["preproc_dir"]) / subject / session
    if not session_dir.is_dir():
        raise FileNotFoundError(
            f"preprocessed session directory does not exist: {session_dir}"
        )

    discovered = []
    ignored = []
    for run_dir in sorted(session_dir.glob("run-*"), key=lambda path: path.name):
        if not run_dir.is_dir():
            continue
        match = re.fullmatch(r"run-(\d{2})", run_dir.name)
        functional = run_dir / "f_downsampled.nii.gz"
        if match is None:
            if functional.exists():
                raise ValueError(
                    f"preprocessed run directory must use run-XX: {run_dir}"
                )
            ignored.append(str(run_dir))
            continue
        if functional.is_file():
            discovered.append((match.group(1), functional))
        else:
            ignored.append(str(run_dir))
    if not discovered:
        raise FileNotFoundError(
            f"no run-XX/f_downsampled.nii.gz files found under {session_dir}"
        )
    runs = [run for run, _ in discovered]
    if runs != sorted(runs, key=int) or len(set(runs)) != len(runs):
        raise ValueError(f"discovered runs are not unique and ordered: {runs}")

    if planned_runs is not None and runs != list(planned_runs):
        missing = [run for run in planned_runs if run not in runs]
        unexpected = [run for run in runs if run not in planned_runs]
        raise ValueError(
            f"{session}: preprocessed runs disagree with the frozen batch "
            f"selection; missing={missing}, unexpected={unexpected}"
        )

    indices = [int(run) - 1 for run in runs]
    design = config.data["glm"]["design"]
    design_runs, design_summary = load_design_runs(design["path"], indices)
    functional_paths = [path for _, path in discovered]
    design_alignment = validate_design_alignment(
        design_runs,
        functional_paths,
        int(config.data["glm"]["drop_last_trs"]),
        run_labels=runs,
        expected_events_per_run=config.data["beta_extraction"][
            "stimuli_per_run"
        ],
    )
    resolver = BidsResolver(config.data["outputs"]["bids_dir"])
    bold_sidecars = []
    for run in runs:
        bold = resolver.one(
            subject=subject,
            session=session,
            datatype="func",
            suffix="bold",
            task=task,
            run=run,
        )
        sidecar = bold.with_name(
            bold.name[:-7] + ".json"
            if bold.name.endswith(".nii.gz")
            else bold.with_suffix(".json").name
        )
        if not sidecar.is_file():
            raise FileNotFoundError(f"run-{run}: missing BOLD sidecar: {sidecar}")
        bold_sidecars.append(str(sidecar))

    data = copy.deepcopy(config.data)
    data["selection"]["runs"] = runs
    data["glm"]["design"]["selected_run_indices"] = indices
    if data["beta_extraction"]["stimuli_per_run"] == "from_design":
        data["beta_extraction"]["stimuli_per_run"] = [
            int(np.count_nonzero(run)) for run in design_runs
        ]
    data["review"]["parameters"]["/selection/runs"] = {
        "source": "auto_discovered_preprocessed_runs_with_bids_design_validation",
        "status": "auto_verified",
    }
    data["review"]["notes"].append(
        f"Auto-selected preprocessed runs for {subject}/{session}: {', '.join(runs)}."
    )
    resolved = PipelineConfig(data, config.source)
    resolved.validate_schema()
    _json_dump(
        Path(data["outputs"]["qc_dir"]) / "glm_run_selection.json",
        {
            "valid": True,
            "source": "preprocessed_session_directory",
            "subject": subject,
            "session": session,
            "session_dir": str(session_dir),
            "runs": runs,
            "functional_paths": [str(path) for path in functional_paths],
            "bold_sidecars": bold_sidecars,
            "selected_run_indices": indices,
            "design_summary": design_summary.__dict__,
            "design_alignment": design_alignment,
            "ignored_run_directories": ignored,
        },
    )
    return resolved


def _validate_auto_runs_request(args: argparse.Namespace) -> None:
    if args.stage not in {
        "project_func_surface",
        "glmsingle",
        "volume_to_surface",
        "mask_betas",
        "qc_report",
    } or args.from_stage not in {
        "validate_design",
        "project_func_surface",
        "glmsingle",
    }:
        raise ValueError(
            "--auto-runs requires a design/surface/GLM start stage and a "
            "project_func_surface through qc_report target stage"
        )


def _parse_glm_session_labels(value: str) -> List[str]:
    labels = []
    for item in value.split(","):
        token = item.strip()
        if token.startswith("ses-"):
            token = token.removeprefix("ses-")
        if not token.isdigit() or int(token) < 1:
            raise ValueError(
                f"invalid session {item!r}; use comma-separated values such as 07,09,10"
            )
        labels.append(f"ses-{int(token):02d}")
    return sorted(set(labels), key=lambda label: int(label.removeprefix("ses-")))


def _run_glm_cross_session(args: argparse.Namespace) -> int:
    batch_path = Path(args.batch).expanduser().resolve()
    payload = load_batch(batch_path)
    if payload.get("review", {}).get("session_order") != "confirmed":
        raise ValueError(
            "batch session order is not confirmed; run confirm-batch first"
        )
    subject = (
        args.subject
        if args.subject.startswith("sub-")
        else f"sub-{args.subject}"
    )
    if payload["subject"] != subject:
        raise ValueError(
            f"requested subject {subject} does not match batch subject "
            f"{payload['subject']}"
        )
    requested = _parse_glm_session_labels(args.sessions)
    if len(requested) < 2:
        raise ValueError("cross-session GLM requires at least two sessions")
    items = {item["session"]: item for item in payload["sessions"]}
    missing = [session for session in requested if session not in items]
    if missing:
        raise ValueError(
            "requested sessions are absent from the batch: " + ", ".join(missing)
        )

    surface_roots = {}
    config_inputs = []
    scientific_settings = []
    for session in requested:
        item = items[session]
        config = PipelineConfig.from_file(Path(item["config"]))
        planned_runs = [str(run) for run in item["runs"]]
        if config.data["selection"]["runs"] != planned_runs:
            raise ValueError(
                f"{session}: config runs disagree with the frozen batch selection; "
                f"planned={planned_runs}, configured="
                f"{config.data['selection']['runs']}"
            )
        config_subject = config.data["selection"]["subjects"][0]
        config_session = config.data["selection"]["sessions"][0]
        if config_subject != subject or config_session != session:
            raise ValueError(
                f"batch session {session} points to config for "
                f"{config_subject}/{config_session}"
            )
        if config.data["glm"]["mode"] != "surface_first":
            raise ValueError(
                f"{session}: cross-session GLM requires glm.mode=surface_first"
            )
        if config.data["glm"]["hemispheres"] != ["lh", "rh"]:
            raise ValueError(
                f"{session}: cross-session GLM requires ordered lh/rh hemispheres"
            )
        required_options = ("wantlibrary", "wantglmdenoise", "wantfracridge")
        disabled = [
            name
            for name in required_options
            if not bool(config.data["glm"]["options"].get(name))
        ]
        if disabled:
            raise ValueError(
                f"{session}: cross-session Type-D GLM requires "
                + ", ".join(disabled)
            )
        surface_roots[session] = (
            Path(config.data["outputs"]["surface_dir"])
            / "functional"
            / subject
        ).expanduser().resolve()
        mask_template = str(config.data["surface"]["mask"])
        try:
            resolved_masks = {
                hemisphere: str(
                    Path(mask_template.format(hemi=hemisphere))
                    .expanduser()
                    .resolve()
                )
                for hemisphere in ("lh", "rh")
            }
        except (IndexError, KeyError, ValueError) as error:
            raise ValueError(
                f"{session}: surface.mask must support the {{hemi}} placeholder"
            ) from error
        setting = {
            "subjects_dir": str(
                Path(config.data["freesurfer"]["subjects_dir"])
                .expanduser()
                .resolve()
            ),
            "surface_space": str(config.data["surface"]["space"]),
            "smoothing_fwhm": float(config.data["surface"]["smoothing_fwhm"]),
            "functional_projection": config.data["surface"][
                "functional_projection"
            ],
            "surface_filename_style": config.data["surface"]["filename_style"],
            "freesurfer_subject": config.data["freesurfer"]["subject_mapping"].get(
                subject
            ),
            "stimdur": float(config.data["glm"]["stimdur"]),
            "glm_options": config.data["glm"]["options"],
            "mask_paths": resolved_masks,
        }
        scientific_settings.append((session, setting))
        config_inputs.append(
            {
                "session": session,
                "config": file_identity(Path(config.source)),
                "planned_runs": planned_runs,
                "surface_root": str(surface_roots[session]),
                **setting,
            }
        )

    reference_settings = scientific_settings[0][1]
    inconsistent = [
        session
        for session, setting in scientific_settings[1:]
        if setting != reference_settings
    ]
    if inconsistent:
        raise ValueError(
            "cross-session scientific settings disagree across configs: "
            + ", ".join(inconsistent)
        )

    profile = getattr(args, "profile", GENERIC_PROFILE)
    global_design = Path(args.global_design).expanduser().resolve()
    experiment = load_experiment_design(
        global_design, surface_roots, profile=profile
    )
    expected_runs = [
        (session, f"run-{int(run):02d}")
        for session in requested
        for run in items[session]["runs"]
    ]
    actual_runs = [
        (spec.session_label, spec.run_label) for spec in experiment.run_specs
    ]
    if actual_runs != expected_runs:
        mismatch_index = next(
            (
                index
                for index, pair in enumerate(zip(actual_runs, expected_runs))
                if pair[0] != pair[1]
            ),
            min(len(actual_runs), len(expected_runs)),
        )
        actual = (
            actual_runs[mismatch_index]
            if mismatch_index < len(actual_runs)
            else None
        )
        expected = (
            expected_runs[mismatch_index]
            if mismatch_index < len(expected_runs)
            else None
        )
        raise ValueError(
            "global design run metadata does not exactly match the frozen batch "
            f"selection at index {mismatch_index}: expected={expected}, "
            f"actual={actual}; "
            f"planned_count={len(expected_runs)}, design_count={len(actual_runs)}"
        )
    if float(experiment.stimdur) != reference_settings["stimdur"]:
        raise ValueError(
            "global design stimdur disagrees with selected session configs: "
            f"{experiment.stimdur} != {reference_settings['stimdur']}"
        )

    surface_check = validate_surface_inputs(experiment)
    subjects_dir = Path(reference_settings["subjects_dir"])
    surface_space = str(reference_settings["surface_space"])
    mask_paths = {
        hemisphere: Path(path)
        for hemisphere, path in reference_settings["mask_paths"].items()
    }
    mask_check = validate_mask_inputs(
        experiment,
        subjects_dir=subjects_dir,
        surface_space=surface_space,
        mask_paths=mask_paths,
    )
    summary = experiment_summary(experiment, surface_check)
    summary["mask_vertices"] = mask_check["selected_vertices"]

    workdir = Path(payload["workdir"]).expanduser().resolve()
    requested_output = getattr(args, "output_root", None)
    output_root = (
        Path(requested_output).expanduser().resolve()
        if requested_output
        else workdir / "glm_cross_session" / subject
    )
    try:
        output_root.relative_to(workdir)
    except ValueError as error:
        raise ValueError(
            "cross-session output root must be inside batch workdir"
        ) from error
    chunklen = int(getattr(args, "chunklen", 2500))
    if chunklen < 1:
        raise ValueError("--chunklen must be at least one")
    seed = int(getattr(args, "seed", 0))

    surface_inputs = {
        (int(row["design_index"]), str(row["hemisphere"])): row
        for row in surface_check["inputs"]
    }
    run_order = [
        {
            "design_index": spec.design_index,
            "session": spec.session_label,
            "run": spec.run_label,
            "functional": {
                hemisphere: surface_inputs[(spec.design_index, hemisphere)]
                for hemisphere in ("lh", "rh")
            },
        }
        for spec in experiment.run_specs
    ]
    cross_modules = [
        Path(load_experiment_design.__code__.co_filename),
        Path(run_cross_session_experiment.__code__.co_filename),
    ]
    plan_candidate = seal_plan(
        kind="batch_glm_cross_session",
        content={
            "batch": str(batch_path),
            "batch_fingerprint": file_identity(batch_path),
            "subject": subject,
            "glm_execution_mode": "cross-session",
            "profile": profile,
            "requested_sessions": requested,
            "global_design": file_identity(global_design),
            "experiment_summary": summary,
            "session_offsets": list(experiment.session_offsets),
            "run_order": run_order,
            "configs": config_inputs,
            "mask_inputs": mask_check["inputs"],
            "output_root": str(output_root),
            "chunklen": chunklen,
            "seed": seed,
            "implementation_fingerprint": {
                "pipeline": implementation_identity(),
                "cross_session_modules": [
                    file_identity(path) for path in cross_modules
                ],
            },
            "policy": {
                "model_scope": "one model over every selected run",
                "hemisphere_scheduling": "lh_then_rh",
                "missing_planned_run": "preflight_failure",
                "cross_validation": "leave_one_session_out",
                "trial_order": "chronological global design order",
                "single_session_output_collision": "forbidden_by_distinct_root",
            },
        },
    )
    glm_plan = write_versioned_plan(
        batch_path.with_name("batch_glm_cross_session_plan.json"),
        plan_candidate,
    )
    report_path = batch_path.with_name("batch_glm_cross_session.json")
    try:
        result = run_cross_session_experiment(
            global_design_path=global_design,
            surface_roots=surface_roots,
            output_root=output_root,
            subject=subject,
            subjects_dir=subjects_dir,
            chunklen=chunklen,
            seed=seed,
            smoothing_fwhm=float(reference_settings["smoothing_fwhm"]),
            profile=profile,
            surface_space=surface_space,
            mask_paths=mask_paths,
            plan_id=str(glm_plan["plan_id"]),
            prevalidated_experiment=experiment,
            prevalidated_surface_check=surface_check,
            prevalidated_mask_check=mask_check,
        )
    except CrossSessionOutputLockError:
        raise
    except BaseException as error:
        atomic_write_json(
            report_path,
            {
                "schema_version": 1,
                "batch": str(batch_path),
                "plan_id": glm_plan["plan_id"],
                "glm_execution_mode": "cross-session",
                "subject": subject,
                "sessions": requested,
                "profile": profile,
                "output_root": str(output_root),
                "status": "failed",
                "valid": False,
                "error": f"{type(error).__name__}: {error}",
            },
        )
        raise
    report = {
        "schema_version": 1,
        "batch": str(batch_path),
        "plan_id": glm_plan["plan_id"],
        "glm_execution_mode": "cross-session",
        "subject": subject,
        "sessions": requested,
        "profile": profile,
        "output_root": str(output_root),
        "status": "completed",
        "valid": bool(result.get("valid")),
        "result": result,
    }
    atomic_write_json(report_path, report)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report["valid"] else 2


def _run_glm_sessions(args: argparse.Namespace) -> int:
    batch_path = Path(args.batch).expanduser().resolve()
    payload = load_batch(batch_path)
    if payload.get("review", {}).get("session_order") != "confirmed":
        raise ValueError(
            "batch session order is not confirmed; run confirm-batch first"
        )
    subject = (
        args.subject
        if args.subject.startswith("sub-")
        else f"sub-{args.subject}"
    )
    if payload["subject"] != subject:
        raise ValueError(
            f"requested subject {subject} does not match batch subject "
            f"{payload['subject']}"
        )
    requested = _parse_glm_session_labels(args.sessions)
    items = {item["session"]: item for item in payload["sessions"]}
    missing = [session for session in requested if session not in items]
    if missing:
        raise ValueError(
            "requested sessions are absent from the batch: "
            + ", ".join(missing)
        )

    batch_order = [item["session"] for item in payload["sessions"]]
    last_requested = max(batch_order.index(session) for session in requested)
    offset_sessions = batch_order[: last_requested + 1]
    resolved = []
    next_stimulus = 0
    for session in offset_sessions:
        config = _config_with_auto_runs(
            PipelineConfig.from_file(Path(items[session]["config"]))
        )
        planned_runs = [str(run) for run in items[session]["runs"]]
        if config.data["selection"]["runs"] != planned_runs:
            discovered = list(config.data["selection"]["runs"])
            raise ValueError(
                f"{session}: preprocessed runs disagree with the frozen batch "
                f"selection; planned={planned_runs}, discovered={discovered}"
            )
        config_subject = config.data["selection"]["subjects"][0]
        config_session = config.data["selection"]["sessions"][0]
        if config_subject != subject or config_session != session:
            raise ValueError(
                f"batch session {session} points to config for "
                f"{config_subject}/{config_session}"
            )
        extraction = config.data["beta_extraction"]
        keep = trial_keep_mask(
            len(config.data["selection"]["runs"]),
            extraction["stimuli_per_run"],
            extraction["remove_every_n"],
        )
        kept_stimuli = int(keep.sum())
        if kept_stimuli < 1:
            raise ValueError(
                f"{session}: trial filtering removes every stimulus"
            )
        start_stimulus = next_stimulus
        stop_stimulus = start_stimulus + kept_stimuli
        resolved.append(
            {
                "session": session,
                "config": config,
                "runs": config.data["selection"]["runs"],
                "num_stimuli": kept_stimuli,
                "start_stim_idx": start_stimulus,
                "end_stim_idx": stop_stimulus - 1,
                "requested": session in requested,
            }
        )
        next_stimulus = stop_stimulus

    execution = dict(DEFAULT_BATCH_EXECUTION)
    execution.update(payload.get("batch_execution") or {})
    configured_workers = getattr(args, "max_parallel_sessions", None)
    max_parallel_sessions = int(
        configured_workers
        if configured_workers is not None
        else execution["glm_session_workers"]
    )
    if max_parallel_sessions < 1:
        raise ValueError("--max-parallel-sessions must be at least one")

    offset_plan = [
        {key: value for key, value in item.items() if key != "config"}
        for item in resolved
    ]
    input_plan = []
    for item in resolved:
        config = item["config"]
        session = str(item["session"])
        task = config.data["selection"]["tasks"][0]
        functional = []
        sidecars = []
        for run in item["runs"]:
            functional_path = (
                Path(config.data["outputs"]["preproc_dir"])
                / subject
                / session
                / f"run-{run}"
                / "f_downsampled.nii.gz"
            )
            functional.append(file_identity(functional_path))
            resolver = BidsResolver(config.data["outputs"]["bids_dir"])
            try:
                bold = resolver.one(
                    subject=subject,
                    session=session,
                    datatype="func",
                    suffix="bold",
                    task=task,
                    run=run,
                )
            except FileNotFoundError:
                bold = (
                    Path(config.data["outputs"]["bids_dir"])
                    / subject
                    / session
                    / "func"
                    / f"{subject}_{session}_task-{task}_run-{run}_bold.nii.gz"
                )
            sidecar = bold.with_name(
                bold.name[:-7] + ".json"
                if bold.name.endswith(".nii.gz")
                else bold.with_suffix(".json").name
            )
            sidecars.append(file_identity(sidecar))
        input_plan.append(
            {
                "session": session,
                "config": file_identity(Path(config.source)),
                "design": file_identity(
                    Path(config.data["glm"]["design"]["path"])
                ),
                "functional": functional,
                "bold_sidecars": sidecars,
                "glm_processing_mode": config.data["glm"]["mode"],
                "glm_options": config.data["glm"]["options"],
                "hemispheres": config.data["glm"]["hemispheres"],
                "output_roots": {
                    key: config.data["outputs"][key]
                    for key in (
                        "glm_dir",
                        "surface_dir",
                        "masked_beta_dir",
                        "qc_dir",
                    )
                },
            }
        )

    plan_candidate = seal_plan(
        kind="batch_glm_single_session",
        content={
            "batch": str(batch_path),
            "batch_fingerprint": file_identity(batch_path),
            "subject": subject,
            "glm_execution_mode": "single-session",
            "requested_sessions": requested,
            "offset_sessions": offset_sessions,
            "offset_plan": offset_plan,
            "inputs": input_plan,
            "max_parallel_sessions": max_parallel_sessions,
            "force_stage": args.force,
            "implementation_fingerprint": implementation_identity(),
            "policy": {
                "model_scope": "one independent model per session",
                "hemisphere_scheduling": "sequential_within_session",
                "result_order": "chronological",
                "missing_planned_run": "preflight_failure",
            },
        },
    )
    glm_plan = write_versioned_plan(
        batch_path.with_name("batch_glm_sessions_plan.json"),
        plan_candidate,
    )

    requested_plans = [item for item in resolved if item["requested"]]
    worker_count = min(max_parallel_sessions, len(requested_plans))
    results_by_session = {}

    def execute(item):
        session = str(item["session"])
        base_config = item["config"]
        start_stimulus = int(item["start_stim_idx"])
        stop_stimulus = int(item["end_stim_idx"]) + 1
        data = copy.deepcopy(base_config.data)
        data["beta_extraction"]["start_stim_idx"] = start_stimulus
        config = PipelineConfig(data, base_config.source)
        config.validate_schema()
        orchestrator = Orchestrator(config)
        run_id = f"{subject}-{session}-glm"
        try:
            identifier = orchestrator.run(
                target_stage="qc_report",
                start_stage="validate_design",
                run_id=run_id,
                force_stage=args.force,
            )
            return {
                "session": session,
                "run_id": identifier,
                "status": "completed",
                "runs": item["runs"],
                "start_stim_idx": start_stimulus,
                "end_stim_idx": stop_stimulus - 1,
            }
        except BaseException as error:
            return {
                "session": session,
                "run_id": run_id,
                "status": "failed",
                "runs": item["runs"],
                "start_stim_idx": start_stimulus,
                "end_stim_idx": stop_stimulus - 1,
                "error": f"{type(error).__name__}: {error}",
            }
        finally:
            orchestrator.close()

    next_index = 0
    active = {}
    stop_submitting = False
    with ThreadPoolExecutor(
        max_workers=worker_count,
        thread_name_prefix="fmri-glm-session",
    ) as executor:
        while next_index < len(requested_plans) and len(active) < worker_count:
            item = requested_plans[next_index]
            active[executor.submit(execute, item)] = item
            next_index += 1
        while active:
            done, _ = wait(set(active), return_when=FIRST_COMPLETED)
            for future in done:
                item = active.pop(future)
                result = future.result()
                results_by_session[str(item["session"])] = result
                if (
                    result["status"] == "failed"
                    and not args.continue_on_error
                ):
                    stop_submitting = True
            while (
                not stop_submitting
                and next_index < len(requested_plans)
                and len(active) < worker_count
            ):
                item = requested_plans[next_index]
                active[executor.submit(execute, item)] = item
                next_index += 1

    for item in requested_plans[next_index:]:
        session = str(item["session"])
        results_by_session[session] = {
            "session": session,
            "run_id": f"{subject}-{session}-glm",
            "status": "blocked_dependency",
            "runs": item["runs"],
            "start_stim_idx": int(item["start_stim_idx"]),
            "end_stim_idx": int(item["end_stim_idx"]),
            "error": "not dispatched after an earlier session failure",
        }
    results = [results_by_session[session] for session in requested]
    report = {
        "schema_version": 1,
        "batch": str(batch_path),
        "plan_id": glm_plan["plan_id"],
        "glm_execution_mode": "single-session",
        "subject": subject,
        "sessions": requested,
        "target_stage": "qc_report",
        "auto_runs": True,
        "max_parallel_sessions": max_parallel_sessions,
        "worker_count": worker_count,
        "offset_plan": offset_plan,
        "results": results,
        "valid": len(results) == len(requested)
        and all(item["status"] == "completed" for item in results),
    }
    report_path = batch_path.with_name("batch_glm_sessions.json")
    atomic_write_json(report_path, report)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if not report["valid"] and not args.continue_on_error:
        failed = next(
            item for item in results if item["status"] == "failed"
        )
        raise RuntimeError(
            f"multi-session GLM stopped at "
            f"{failed['session']}: {failed['error']}"
        )
    return 0 if report["valid"] else 2


def _run(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    if args.auto_runs:
        _validate_auto_runs_request(args)
        config = _config_with_auto_runs(config)
    orchestrator = Orchestrator(config)
    try:
        run_id = orchestrator.run(
            target_stage=args.stage,
            start_stage=args.from_stage,
            run_id=args.run_id,
            force_stage=args.force,
        )
    finally:
        orchestrator.close()
    print(run_id)
    return 0


def _resume(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    if args.auto_runs:
        _validate_auto_runs_request(args)
        config = _config_with_auto_runs(config)
    orchestrator = Orchestrator(config)
    try:
        run_id = args.run_id or orchestrator.state.latest_run_id()
        if run_id is None:
            raise ValueError("no prior run is available to resume")
        run_id = orchestrator.run(
            target_stage=args.stage,
            start_stage=args.from_stage,
            run_id=run_id,
            force_stage=args.force,
        )
    finally:
        orchestrator.close()
    print(run_id)
    return 0


def _status(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    state = StateStore(config.state_db)
    try:
        run_id = args.run_id or state.latest_run_id()
        payload = state.status(run_id) if run_id else state.status()
    finally:
        state.close()
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0


def _qc_report(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    state = StateStore(config.state_db)
    try:
        run_id = args.run_id or state.latest_run_id() or "standalone-qc"
        tasks = state.status(run_id)
    finally:
        state.close()
    outputs = write_preprocessing_qc_report(
        config,
        run_id=run_id,
        tasks=tasks,
        runs=args.runs,
    )
    qc_dir = Path(config.data["outputs"]["qc_dir"])
    print(
        json.dumps(
            {
                "run_id": run_id,
                "runs": args.runs or config.data["selection"]["runs"],
                "qc_summary": str(qc_dir / "qc_summary.json"),
                "html_report": str(qc_dir / "qc_report.html"),
                "outputs": [str(path) for path in outputs],
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def _qc_judge(args: argparse.Namespace) -> int:
    if args.batch:
        if getattr(args, "runs", None):
            raise ValueError(
                "--runs applies to single-session mode (--config) only"
            )
        sessions = None
        if getattr(args, "sessions", None):
            sessions = (
                None
                if args.sessions.strip().lower() == "all"
                else _parse_glm_session_labels(args.sessions)
            )
        report = judge_batch(
            Path(args.batch),
            sessions=sessions,
            skip_visual=bool(args.skip_visual),
            force_visual=bool(getattr(args, "visual", False)),
            force=bool(args.force),
        )
        print(json.dumps(report, indent=2, ensure_ascii=False))
        return 0 if report["valid"] else 2

    if getattr(args, "sessions", None):
        raise ValueError("--sessions applies to batch mode (--batch) only")

    config = PipelineConfig.from_file(args.config)
    qc_judge_config = config.data.get("qc_judge", {}) or {}
    thresholds = qc_judge_config.get("thresholds") or {}
    min_group = qc_judge_config.get("min_anomaly_group_size", 5)
    z_threshold = qc_judge_config.get("anomaly_z_threshold", ANOMALY_Z_THRESHOLD)
    visual_config = qc_judge_config.get("visual", {}) or {}

    visual_agent = None
    skip_visual = bool(args.skip_visual) or not visual_config.get("enabled")
    if getattr(args, "visual", False) and not args.skip_visual:
        skip_visual = False
    if not skip_visual:
        from .agents.qc_agent import build_visual_agent_from_config

        visual_agent = build_visual_agent_from_config(visual_config)

    summary = judge_session(
        config,
        runs=args.runs,
        skip_visual=skip_visual,
        force=bool(args.force),
        thresholds=thresholds,
        visual_agent=visual_agent,
        min_anomaly_group_size=int(min_group),
        anomaly_z_threshold=float(z_threshold),
    )
    counts = summary.counts()
    total = len(summary.records)
    print(
        json.dumps(
            {
                "subject": summary.subject,
                "session": summary.session,
                "runs": total,
                "verdicts": counts,
                "review_or_fail": [
                    f"{record.run}:{record.verdict.value}"
                    for record in sorted(summary.records, key=lambda item: item.run)
                    if record.verdict.value != "PASS"
                ],
                "output_dir": str(summary.output_dir),
                "summary_csv": str(summary.output_dir / "qc_judge_summary.csv"),
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def _qc_label(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    if args.run:
        runs = [args.run]
    else:
        runs = []
        for token in str(args.runs).split(","):
            run = token.strip()
            if not run:
                raise ValueError(
                    f"invalid --runs value {args.runs!r}; use comma-separated "
                    "run labels such as 02,04,05"
                )
            if run not in runs:
                runs.append(run)
    records = label_runs(
        config,
        runs=runs,
        label=args.label,
        reviewer=args.reviewer,
        note=args.note,
        checkpoint=args.checkpoint, evidence_id=args.evidence_id,
        adjudicate=args.adjudicate, based_on=args.based_on or (),
        model_visible=False if args.blind else None,
    )
    print(
        json.dumps(
            {
                "checkpoint": args.checkpoint or "run",
                "annotation_label": args.label,
                "annotation_reviewer": args.reviewer,
                "labeled": [
                    {"run": record.run, "evidence_id": args.evidence_id}
                    if args.checkpoint else {
                        "run": record.run,
                        "human_label": record.human_label,
                        "human_reviewer": record.human_reviewer,
                        "human_note": record.human_note,
                        "human_timestamp_utc": record.human_timestamp_utc,
                    }
                    for record in records
                ],
                "record_dir": str(
                    Path(config.data["outputs"]["qc_dir"]).expanduser()
                    .resolve()
                    / "qc_judge"
                ),
                "next_step": "run 'fmri-agent qc-review --config ...' "
                "to refresh the human-review page",
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def _qc_review(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    status = review_status(config)
    output = (
        Path(args.output).expanduser().resolve() if args.output else None
    )
    html_path = write_review_html(
        config,
        include_pass=bool(args.include_pass), output=output,
        blind=args.blind, checkpoint=args.checkpoint, seed=args.seed,
    )
    if args.blind:
        print(json.dumps({"total": status["total"], "html_report": str(html_path),
                          "blind": True}, indent=2))
        return 0
    export_path = export_records_csv(config)
    print(
        json.dumps(
            {
                "total": status["total"],
                "verdicts": status["verdicts"],
                "pending_human_review": len(status["pending_human_review"]),
                "html_report": str(html_path),
                "csv_export": str(export_path),
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def _qc_export(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    output = (
        Path(args.output).expanduser().resolve() if args.output else None
    )
    exporter = export_annotations_csv if args.format == "annotations" else export_records_csv
    path = exporter(config, output=output)
    print(json.dumps({"csv_export": str(path)}, indent=2))
    return 0


def _verify_reference(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    report = validate_preprocessing_reference(
        config, args.reference_preproc_root, output_path=args.output,
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0


def _require_valid_qc(path: Path) -> None:
    if not path.is_file():
        raise ValueError(f"required upstream QC report is missing: {path}")
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as error:
        raise ValueError(f"upstream QC report is invalid JSON: {path}") from error
    if payload.get("valid") is not True:
        raise ValueError(f"upstream QC report did not pass: {path}")


def _preprocess_existing(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    target = "preprocess_func" if config.design_pending else "validate_design"
    config.assert_runnable(target)
    qc_dir = Path(config.data["outputs"]["qc_dir"])
    for name in ("bids_validation.json", "dicom_bids_audit.json"):
        _require_valid_qc(qc_dir / name)

    state = StateStore(config.state_db)
    runner = CommandRunner(
        Path(config.data["outputs"]["logs_dir"]) / "commands.jsonl",
        env=runtime_environment(config),
    )
    context = StageContext(config, runner, state, args.run_id)
    try:
        context.current_stage = "preprocess_func"
        outputs = preprocess_func(context)
        design_outputs = []
        if not config.design_pending:
            context.current_stage = "validate_design"
            design_outputs = validate_design(context)
    finally:
        state.close()
    print(
        json.dumps(
            {
                "run_id": args.run_id,
                "runs": config.data["selection"]["runs"],
                "preprocessing_outputs": [str(path) for path in outputs],
                "design_outputs": [str(path) for path in design_outputs],
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="fmri-agent")
    subparsers = parser.add_subparsers(dest="command", required=True)
    stage_choices = [*STAGES, "all"]

    plan = subparsers.add_parser(
        "plan", help="discover data and generate pipeline.yaml"
    )
    plan.add_argument("--data", required=True)
    plan.add_argument("--workdir", required=True)
    plan.add_argument("--subject", required=True)
    plan.add_argument("--session", required=True)
    plan.add_argument("--design")
    plan.add_argument("--runs", nargs="+", default=["01"])
    plan.add_argument("--dataset-id")
    plan.add_argument("--author", action="append", default=[])
    plan.add_argument("--freesurfer-subject")
    plan.add_argument("--external-t1")
    plan.add_argument("--slice-timing-file")
    plan.set_defaults(handler=_plan)

    plan_batch = subparsers.add_parser(
        "plan-batch", help="discover and plan all chronological session directories"
    )
    plan_batch.add_argument("--data-root", required=True)
    plan_batch.add_argument("--workdir", required=True)
    plan_batch.add_argument("--subject", required=True)
    plan_batch.add_argument("--design-root")
    plan_batch.add_argument("--runs", nargs="+")
    plan_batch.add_argument("--dataset-id")
    plan_batch.add_argument("--author", action="append", default=[])
    plan_batch.add_argument("--freesurfer-subject", required=True)
    plan_batch.add_argument("--external-t1")
    plan_batch.add_argument(
        "--anatomy-session",
        help="fixed acquisition protocol requires ses-01 when specified",
    )
    plan_batch.add_argument("--slice-timing-file")
    plan_batch.set_defaults(handler=_plan_batch)

    confirm = subparsers.add_parser(
        "confirm-batch", help="confirm the reviewed batch manifest and parameters"
    )
    confirm.add_argument("--batch", required=True)
    confirm.add_argument("--reviewer", required=True)
    confirm.set_defaults(handler=_confirm_batch)

    attach = subparsers.add_parser(
        "attach-design", help="attach session design matrices to a batch"
    )
    attach.add_argument("--batch", required=True)
    attach.add_argument("--design-root", required=True)
    attach.set_defaults(handler=_attach_design)

    preprocess_sessions = subparsers.add_parser(
        "run-preprocess-sessions",
        help="preprocess selected sessions through one rolling subject-level run queue",
    )
    preprocess_sessions.add_argument("--batch", required=True)
    preprocess_sessions.add_argument(
        "--sessions",
        default="all",
        help="all or comma-separated sessions such as 01,02,03",
    )
    preprocess_sessions.add_argument("--max-run-workers", type=int)
    preprocess_sessions.add_argument("--max-heavy-workers", type=int)
    preprocess_sessions.add_argument("--max-io-workers", type=int)
    preprocess_sessions.add_argument("--memory-budget-gb", type=float)
    preprocess_sessions.add_argument("--memory-reserve-gb", type=float)
    preprocess_sessions.add_argument("--applywarp-memory-gb", type=float)
    preprocess_sessions.add_argument("--mri-convert-memory-gb", type=float)
    preprocess_sessions.add_argument("--fail-fast", action="store_true")
    preprocess_sessions.add_argument(
        "--retry-failed",
        action="store_true",
        help="retry failed tasks when their attempt count is below max_attempts",
    )
    preprocess_sessions.add_argument(
        "--skip-prepare",
        action="store_true",
        help="require existing conversion, anatomy, FreeSurfer, and field-map outputs",
    )
    preprocess_sessions.add_argument(
        "--force",
        choices=STAGES[: STAGES.index("freesurfer_prepare") + 1],
    )
    preprocess_sessions.set_defaults(handler=_run_preprocess_sessions)

    batch_run = subparsers.add_parser(
        "run-batch", help="run selected confirmed batch sessions sequentially"
    )
    batch_run.add_argument("--batch", required=True)
    batch_run.add_argument(
        "--sessions",
        default="all",
        help="all or comma-separated sessions such as 01,02,03",
    )
    batch_run.add_argument("--stage", required=True, choices=stage_choices)
    batch_run.add_argument(
        "--from-stage",
        choices=STAGES,
        help=(
            "set the included start stage for every selected session; matching "
            "results may still be reused unless --force is specified"
        ),
    )
    batch_run.add_argument("--force", choices=STAGES)
    batch_run.add_argument("--continue-on-error", action="store_true")
    batch_run.set_defaults(handler=_run_batch)

    glm_sessions = subparsers.add_parser(
        "run-glm-sessions",
        help=(
            "run GLMsingle, surface projection, beta masking, and final QC for "
            "selected sessions"
        ),
    )
    glm_sessions.add_argument("--batch", required=True)
    glm_sessions.add_argument("--subject", required=True)
    glm_sessions.add_argument(
        "--sessions",
        required=True,
        help="comma-separated sessions such as 07,09,10,14",
    )
    glm_sessions.add_argument(
        "--max-parallel-sessions",
        type=int,
        help="maximum independent session GLM workflows (default: batch setting)",
    )
    glm_sessions.add_argument(
        "--force",
        choices=(
            "validate_design",
            "project_func_surface",
            "glmsingle",
            "volume_to_surface",
            "mask_betas",
            "qc_report",
        ),
    )
    glm_sessions.add_argument("--continue-on-error", action="store_true")
    glm_sessions.set_defaults(handler=_run_glm_sessions)

    glm_cross_session = subparsers.add_parser(
        "run-glm-cross-session",
        help="fit one reviewed GLMsingle model over multiple sessions",
    )
    glm_cross_session.add_argument("--batch", required=True)
    glm_cross_session.add_argument("--subject", required=True)
    glm_cross_session.add_argument(
        "--sessions",
        required=True,
        help="comma-separated sessions in the reviewed global design",
    )
    glm_cross_session.add_argument("--global-design", required=True)
    glm_cross_session.add_argument(
        "--profile", choices=EXPERIMENT_PROFILES, default=GENERIC_PROFILE
    )
    glm_cross_session.add_argument(
        "--output-root",
        help="optional output inside the batch workdir",
    )
    glm_cross_session.add_argument("--chunklen", type=int, default=2500)
    glm_cross_session.add_argument("--seed", type=int, default=0)
    glm_cross_session.set_defaults(handler=_run_glm_cross_session)

    validate = subparsers.add_parser(
        "validate", help="validate config and confirmations"
    )
    validate.add_argument("--config", required=True)
    validate.add_argument("--stage", default="validate_design", choices=stage_choices)
    validate.set_defaults(handler=_validate)

    run = subparsers.add_parser("run", help="run the deterministic pipeline")
    run.add_argument("--config", required=True)
    run.add_argument("--stage", default="validate_design", choices=stage_choices)
    run.add_argument(
        "--from-stage",
        choices=STAGES,
        help=(
            "set an explicit dependency-chain boundary at this included stage; "
            "this does not mean after the stage, and matching results may still "
            "be reused unless --force is specified"
        ),
    )
    run.add_argument(
        "--auto-runs",
        action="store_true",
        help=(
            "discover completed run-XX preprocessing outputs for the "
            "GLM-to-beta workflow"
        ),
    )
    run.add_argument("--run-id")
    run.add_argument("--force", choices=STAGES)
    run.set_defaults(handler=_run)

    resume = subparsers.add_parser("resume", help="resume the latest or specified run")
    resume.add_argument("--config", required=True)
    resume.add_argument("--stage", default="validate_design", choices=stage_choices)
    resume.add_argument(
        "--from-stage",
        choices=STAGES,
        help=(
            "set an explicit dependency-chain boundary at this included stage; "
            "this does not mean after the stage, and matching results may still "
            "be reused unless --force is specified"
        ),
    )
    resume.add_argument(
        "--auto-runs",
        action="store_true",
        help=(
            "rediscover completed run-XX preprocessing outputs for the "
            "GLM-to-beta workflow"
        ),
    )
    resume.add_argument("--run-id")
    resume.add_argument("--force", choices=STAGES)
    resume.set_defaults(handler=_resume)

    status = subparsers.add_parser("status", help="show run/task state")
    status.add_argument("--config", required=True)
    status.add_argument("--run-id")
    status.set_defaults(handler=_status)

    qc = subparsers.add_parser(
        "build-qc-report",
        help="build or rebuild visual preprocessing QC from existing outputs",
    )
    qc.add_argument("--config", required=True)
    qc.add_argument("--run-id")
    qc.add_argument(
        "--runs",
        nargs="+",
        help="configured run labels to include, for example 01 02",
    )
    qc.set_defaults(handler=_qc_report)

    qc_judge = subparsers.add_parser(
        "qc-judge",
        help="run automated QC judging (metrics + anomaly + optional visual agent)",
    )
    qc_source = qc_judge.add_mutually_exclusive_group(required=True)
    qc_source.add_argument(
        "--config", help="session pipeline.yaml to judge (single-session mode)"
    )
    qc_source.add_argument(
        "--batch",
        help=(
            "batch.yaml to judge; every selected session is judged with its "
            "own pipeline config and a cross-session dashboard is written "
            "next to the batch manifest"
        ),
    )
    qc_judge.add_argument(
        "--sessions",
        help=(
            "batch mode only: comma-separated session numbers such as 01,03 "
            "(default: all batch sessions)"
        ),
    )
    qc_judge.add_argument(
        "--runs",
        nargs="+",
        help="configured run labels to judge, for example 01 02 (default: all)",
    )
    qc_judge.add_argument(
        "--skip-visual",
        action="store_true",
        help="skip the visual QC agent; judge on quantitative metrics only",
    )
    qc_judge.add_argument(
        "--visual",
        action="store_true",
        help=(
            "force-enable the visual QC agent even when qc_judge.visual."
            "enabled is not set in the config"
        ),
    )
    qc_judge.add_argument(
        "--force",
        action="store_true",
        help="re-judge runs that already have QC records (human labels kept)",
    )
    qc_judge.set_defaults(handler=_qc_judge)

    qc_label = subparsers.add_parser(
        "qc-label",
        help="record the final human verdict for one or more runs",
    )
    qc_label.add_argument("--config", required=True)
    qc_run_group = qc_label.add_mutually_exclusive_group(required=True)
    qc_run_group.add_argument("--run", help="single run label, e.g. 09")
    qc_run_group.add_argument(
        "--runs",
        help=(
            "comma-separated run labels receiving the same verdict, "
            "e.g. 02,04,05"
        ),
    )
    qc_label.add_argument(
        "--label",
        required=True,
        choices=("pass", "fail", "uncertain"),
        help="final human verdict for the run(s)",
    )
    qc_label.add_argument(
        "--reviewer", required=True, help="who made this call (provenance)"
    )
    qc_label.add_argument("--note", help="optional free-text justification")
    qc_label.add_argument("--checkpoint", choices=("t1_extraction", "bold_to_t1"))
    qc_label.add_argument("--evidence-id", help="frozen evidence ID from the review page")
    qc_label.add_argument("--blind", action="store_true", help="record that model judgments were hidden")
    qc_label.add_argument("--adjudicate", action="store_true")
    qc_label.add_argument("--based-on", nargs="+", help="current expert event IDs for adjudication")
    qc_label.set_defaults(handler=_qc_label)

    qc_review = subparsers.add_parser(
        "qc-review",
        help="build the human-review HTML page and refresh the CSV export",
    )
    qc_review.add_argument("--config", required=True)
    qc_review.add_argument("--output", help="alternative HTML output path")
    qc_review.add_argument(
        "--include-pass",
        action="store_true",
        help="also list PASS runs in the review page",
    )
    qc_review.add_argument("--blind", action="store_true", help="all cases, frozen evidence, no model answers")
    qc_review.add_argument("--checkpoint", choices=("t1_extraction", "bold_to_t1"),
                           help="blind mode only; default bold_to_t1")
    qc_review.add_argument("--seed", type=int, default=0, help="blind case-order seed")
    qc_review.set_defaults(handler=_qc_review)

    qc_export = subparsers.add_parser(
        "qc-export",
        help="export all QC records into one flat CSV (benchmark dataset)",
    )
    qc_export.add_argument("--config", required=True)
    qc_export.add_argument("--output", help="destination CSV path")
    qc_export.add_argument("--format", choices=("records", "annotations"), default="records")
    qc_export.set_defaults(handler=_qc_export)


    verify_reference = subparsers.add_parser(
        "verify-reference",
        help="compare selected preprocessing runs with historical reference outputs",
    )
    verify_reference.add_argument("--config", required=True)
    verify_reference.add_argument("--reference-preproc-root", required=True)
    verify_reference.add_argument("--output")
    verify_reference.set_defaults(handler=_verify_reference)

    preprocess_existing = subparsers.add_parser(
        "preprocess-existing",
        help="preprocess selected runs using an already validated BIDS dataset",
    )
    preprocess_existing.add_argument("--config", required=True)
    preprocess_existing.add_argument("--run-id", required=True)
    preprocess_existing.set_defaults(handler=_preprocess_existing)
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.handler(args))
    except (ConfigError, FileNotFoundError, RuntimeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
