"""Public ``fmri-agent`` command-line interface."""

from __future__ import annotations

import argparse
import copy
import json
import re
import sys
from pathlib import Path
from typing import List, Optional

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
from .qc import write_preprocessing_qc_report
from .reference_validation import validate_preprocessing_reference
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
    report = run_batch(
        Path(args.batch),
        args.stage,
        continue_on_error=args.continue_on_error,
        force_stage=args.force,
    )
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report["valid"] else 2


def _validate(args: argparse.Namespace) -> int:
    config = PipelineConfig.from_file(args.config)
    config.assert_runnable(args.stage)
    print(f"Configuration is valid and runnable through {args.stage}.")
    return 0


def _config_with_auto_runs(config: PipelineConfig) -> PipelineConfig:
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


def _run_glm_sessions(args: argparse.Namespace) -> int:
    batch_path = Path(args.batch).expanduser().resolve()
    payload = load_batch(batch_path)
    if payload.get("review", {}).get("session_order") != "confirmed":
        raise ValueError(
            "batch session order is not confirmed; run confirm-batch first"
        )
    subject = args.subject if args.subject.startswith("sub-") else f"sub-{args.subject}"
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
            "requested sessions are absent from the batch: " + ", ".join(missing)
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
            raise ValueError(f"{session}: trial filtering removes every stimulus")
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

    results = []
    for plan in resolved:
        if not plan["requested"]:
            continue
        session = str(plan["session"])
        base_config = plan["config"]
        start_stimulus = int(plan["start_stim_idx"])
        stop_stimulus = int(plan["end_stim_idx"]) + 1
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
            results.append(
                {
                    "session": session,
                    "run_id": identifier,
                    "status": "completed",
                    "runs": plan["runs"],
                    "start_stim_idx": start_stimulus,
                    "end_stim_idx": stop_stimulus - 1,
                }
            )
        except Exception as error:
            results.append(
                {
                    "session": session,
                    "run_id": run_id,
                    "status": "failed",
                    "runs": plan["runs"],
                    "start_stim_idx": start_stimulus,
                    "end_stim_idx": stop_stimulus - 1,
                    "error": str(error),
                }
            )
            if not args.continue_on_error:
                break
        finally:
            orchestrator.close()

    report = {
        "batch": str(batch_path),
        "subject": subject,
        "sessions": requested,
        "target_stage": "qc_report",
        "auto_runs": True,
        "offset_plan": [
            {key: value for key, value in plan.items() if key != "config"}
            for plan in resolved
        ],
        "results": results,
        "valid": len(results) == len(requested)
        and all(item["status"] == "completed" for item in results),
    }
    report_path = batch_path.with_name("batch_glm_sessions.json")
    _json_dump(report_path, report)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if not report["valid"] and not args.continue_on_error:
        failed = next(item for item in results if item["status"] == "failed")
        raise RuntimeError(
            f"multi-session GLM stopped at {failed['session']}: {failed['error']}"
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
    plan_batch.add_argument("--freesurfer-subject")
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

    batch_run = subparsers.add_parser(
        "run-batch", help="run each confirmed batch session sequentially"
    )
    batch_run.add_argument("--batch", required=True)
    batch_run.add_argument("--stage", required=True, choices=stage_choices)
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
