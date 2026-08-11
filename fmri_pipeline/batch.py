"""Batch planning for chronologically ordered single-subject sessions."""

from __future__ import annotations

import copy
import csv
import json
import re
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import yaml

from .bids_finalize import write_events_files
from .batch_preflight import (
    BATCH_MANIFEST_FIELDS,
    batch_manifest_rows,
    validate_batch_plan_artifacts,
)
from .config import PipelineConfig
from .discovery import (
    DicomSeries,
    _inspect_design,
    build_sample_plan,
    manifest_payload,
)
from .orchestrator import Orchestrator, dry_run, selected_stages
from .protocol import (
    PROTOCOL_ANATOMY_SESSION,
    PROTOCOL_REGISTRATION_RUN,
    PROTOCOL_REGISTRATION_SESSION,
)
from .runtime import DEFAULT_BATCH_EXECUTION

SESSION_AUXILIARY_DIRS = {"Session_design"}


@dataclass(frozen=True)
class SessionCandidate:
    source_dir: Path
    series: List[DicomSeries]
    acquisition_time: str
    time_source: str


def _json_dump(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)


def discover_session_directories(data_root: Path) -> List[Path]:
    root = Path(data_root).expanduser().resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"batch data root does not exist: {root}")
    sessions = sorted(
        path.resolve()
        for path in root.iterdir()
        if (
            path.is_dir()
            and not path.name.startswith(".")
            and path.name not in SESSION_AUXILIARY_DIRS
        )
    )
    if not sessions:
        raise ValueError(f"batch data root contains no session directories: {root}")
    return sessions


def _parse_date(value: object) -> Optional[str]:
    digits = re.sub(r"\D", "", str(value or ""))
    return digits[:8] if len(digits) >= 8 else None


def _parse_time(value: object) -> Optional[str]:
    text = str(value or "").strip()
    if not text:
        return None
    if ":" in text:
        parts = re.findall(r"\d+", text)
        if len(parts) < 3:
            return None
        hour, minute, second = (int(parts[index]) for index in range(3))
        fraction = (parts[3] if len(parts) > 3 else "")[:6].ljust(6, "0")
    else:
        whole, _, decimal = text.partition(".")
        digits = re.sub(r"\D", "", whole)
        if len(digits) < 6:
            return None
        hour, minute, second = int(digits[:2]), int(digits[2:4]), int(digits[4:6])
        fraction = re.sub(r"\D", "", decimal)[:6].ljust(6, "0")
    try:
        datetime(2000, 1, 1, hour, minute, second)
    except ValueError:
        return None
    return f"{hour:02d}{minute:02d}{second:02d}{fraction}"


def _metadata_datetime(series: Sequence[DicomSeries]) -> Optional[str]:
    values: List[str] = []
    for item in series:
        try:
            metadata = json.loads(Path(item.json_path).read_text(encoding="utf-8"))
        except (FileNotFoundError, json.JSONDecodeError):
            continue
        direct = re.sub(r"\D", "", str(metadata.get("AcquisitionDateTime", "")))
        if len(direct) >= 14:
            values.append(direct[:20].ljust(20, "0"))
            continue
        date = next(
            (
                parsed
                for field in ("AcquisitionDate", "SeriesDate", "StudyDate")
                if (parsed := _parse_date(metadata.get(field))) is not None
            ),
            None,
        )
        time = next(
            (
                parsed
                for field in ("AcquisitionTime", "SeriesTime", "StudyTime")
                if (parsed := _parse_time(metadata.get(field))) is not None
            ),
            None,
        )
        if date and time:
            values.append(date + time)
    return min(values) if values else None


def _directory_datetime(path: Path) -> Optional[str]:
    matches = list(re.finditer(r"(?<!\d)(20\d{6})[_-]?(\d{6})(?!\d)", path.name))
    if not matches:
        return None
    date, time = matches[-1].groups()
    try:
        datetime.strptime(date + time, "%Y%m%d%H%M%S")
    except ValueError:
        return None
    return date + time + "000000"


def session_candidate(source_dir: Path, series: List[DicomSeries]) -> SessionCandidate:
    timestamp = _metadata_datetime(series)
    source = "dicom_metadata"
    if timestamp is None:
        timestamp = _directory_datetime(source_dir)
        source = "directory_timestamp"
    if timestamp is None:
        raise ValueError(
            f"cannot determine acquisition date/time for session directory: {source_dir}"
        )
    return SessionCandidate(
        source_dir=Path(source_dir).resolve(),
        series=series,
        acquisition_time=timestamp,
        time_source=source,
    )


def _canonical_label(value: str, prefix: str) -> str:
    label = str(value).removeprefix(f"{prefix}-")
    if not label or not re.fullmatch(r"[A-Za-z0-9]+", label):
        raise ValueError(f"invalid BIDS {prefix} label: {value!r}")
    return f"{prefix}-{label}"


def resolve_design_path(
    design_root: Optional[Path], subject: str, session: str
) -> Optional[Path]:
    if design_root is None:
        return None
    root = Path(design_root).expanduser().resolve()
    if not root.is_dir():
        raise FileNotFoundError(f"design root does not exist: {root}")
    index = int(session.removeprefix("ses-"))
    names = {
        f"{subject}_{session}.npy",
        f"{subject}_{session}_design.npy",
        f"{session}.npy",
        f"{session}_design.npy",
        f"session_{index:02d}.npy",
        f"session_{index:02d}_design.npy",
        f"session-{index:02d}.npy",
        f"session-{index:02d}_design.npy",
        f"{index:02d}.npy",
        f"{index:02d}_design.npy",
    }
    matches = sorted({path.resolve() for name in names for path in root.rglob(name)})
    if len(matches) > 1:
        raise ValueError(
            f"multiple design files match {subject} {session}: "
            + ", ".join(str(path) for path in matches)
        )
    return matches[0] if matches else None


def _write_batch_files(batch_path: Path, payload: Dict[str, object]) -> None:
    batch_path.parent.mkdir(parents=True, exist_ok=True)
    with batch_path.open("w", encoding="utf-8") as handle:
        yaml.safe_dump(payload, handle, sort_keys=False, allow_unicode=True)
    manifest = batch_path.with_name("batch_manifest.tsv")
    with manifest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=BATCH_MANIFEST_FIELDS,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(batch_manifest_rows(payload))


def build_batch_plan(
    *,
    data_root: Path,
    workdir: Path,
    subject: str,
    candidates: Sequence[SessionCandidate],
    design_root: Optional[Path],
    selected_runs: Optional[Sequence[str]],
    dataset_id: Optional[str],
    authors: Sequence[str],
    freesurfer_subject: Optional[str],
    anatomy_session: Optional[str] = None,
    slice_timing_file: Optional[Path] = None,
    external_t1: Optional[Path] = None,
) -> Path:
    if not candidates:
        raise ValueError("batch planning requires at least one discovered session")
    subject = _canonical_label(subject, "sub")
    work = Path(workdir).expanduser().resolve()
    ordered = sorted(candidates, key=lambda item: item.acquisition_time)
    timestamps = [item.acquisition_time for item in ordered]
    if len(set(timestamps)) != len(timestamps):
        raise ValueError("multiple session directories have the same acquisition time")
    labeled: List[Tuple[str, SessionCandidate]] = [
        (f"ses-{index:02d}", candidate)
        for index, candidate in enumerate(ordered, start=1)
    ]
    anatomy_label = PROTOCOL_ANATOMY_SESSION
    if anatomy_session is not None:
        requested_anatomy = _canonical_label(anatomy_session, "ses")
        if requested_anatomy != anatomy_label:
            raise ValueError(
                "the acquisition protocol requires anatomy_session ses-01; "
                f"received {requested_anatomy}"
            )

    first_t1_count = sum(item.kind == "t1w" for item in labeled[0][1].series)
    if external_t1 is not None and first_t1_count:
        raise ValueError(
            "external T1 conflicts with a T1w series discovered in ses-01 DICOM"
        )
    if external_t1 is None and first_t1_count != 1:
        raise ValueError(
            "the acquisition protocol requires exactly one T1w series in ses-01 "
            "or --external-t1 when no T1w was acquired; "
            f"found {first_t1_count} in {labeled[0][1].source_dir}"
        )
    later_t1_sessions = [
        session
        for session, candidate in labeled[1:]
        if any(item.kind == "t1w" for item in candidate.series)
    ]
    if later_t1_sessions:
        raise ValueError(
            "the acquisition protocol allows T1w only in ses-01; found T1w in "
            + ", ".join(later_t1_sessions)
        )

    anatomy_work = work / anatomy_label
    anatomy_t1 = (
        anatomy_work
        / "bids"
        / subject
        / anatomy_label
        / "anat"
        / f"{subject}_{anatomy_label}_T1w.nii.gz"
    )
    shared_preproc = work / "preproc"
    anatomy_preproc = shared_preproc / subject / anatomy_label / "anat_fieldmap"
    sessions: List[Dict[str, object]] = []
    for session, candidate in labeled:
        bold = sorted(
            (item for item in candidate.series if item.kind == "bold"),
            key=lambda item: item.series_number,
        )
        if not bold:
            raise ValueError(f"no BOLD series detected in {candidate.source_dir}")
        runs = (
            list(selected_runs)
            if selected_runs is not None
            else [f"{index:02d}" for index in range(1, len(bold) + 1)]
        )
        design_path = resolve_design_path(design_root, subject, session)
        session_work = work / session
        shared_anatomy = None
        if session != anatomy_label:
            shared_anatomy = {
                "strategy": "shared_session_preprocessed",
                "source_session": anatomy_label,
                "t1_path": str(anatomy_t1),
                "preproc_dir": str(anatomy_preproc),
            }
        config = build_sample_plan(
            source_root=candidate.source_dir,
            workdir=session_work,
            subject=subject,
            session=session,
            design_path=design_path,
            series=candidate.series,
            selected_runs=runs,
            dataset_id=dataset_id,
            authors=list(authors),
            freesurfer_subject=freesurfer_subject,
            external_t1=external_t1 if session == anatomy_label else None,
            shared_anatomy=shared_anatomy,
            slice_timing_file=slice_timing_file,
        )
        # Match the original subject-level preprocessing tree shared by sessions.
        config.data["outputs"]["workdir"] = str(work)
        if (
            session == PROTOCOL_REGISTRATION_SESSION
            and PROTOCOL_REGISTRATION_RUN not in config.data["selection"]["runs"]
        ):
            raise ValueError(
                "ses-01/run-01 must be selected to generate shared bbregister outputs"
            )
        config.data["outputs"]["preproc_dir"] = str(shared_preproc)
        config.data["review"]["notes"].append(
            f"Batch assigned {session} from {candidate.time_source}: "
            f"{candidate.acquisition_time}."
        )
        config_path = config.save(session_work / "pipeline.yaml")
        _json_dump(
            session_work / "run_manifest.json",
            manifest_payload(candidate.series, config.data["selection"]["runs"]),
        )
        target = "preprocess_func" if config.design_pending else "validate_design"
        _json_dump(session_work / "dry_run.json", dry_run(config, target))
        sessions.append(
            {
                "session": session,
                "acquisition_time": candidate.acquisition_time,
                "time_source": candidate.time_source,
                "source_dir": str(candidate.source_dir),
                "runs": config.data["selection"]["runs"],
                "has_t1": (
                    session == anatomy_label
                    and (
                        any(item.kind == "t1w" for item in candidate.series)
                        or external_t1 is not None
                    )
                ),
                "t1_source": (
                    "external"
                    if session == anatomy_label and external_t1 is not None
                    else "dicom"
                    if session == anatomy_label
                    else "shared_ses-01"
                ),
                "anatomy_source_session": anatomy_label,
                "design_path": str(design_path) if design_path else None,
                "design_status": config.data["review"]["parameters"]["/glm/design"][
                    "status"
                ],
                "config": str(config_path),
            }
        )
    payload: Dict[str, object] = {
        "schema_version": 1,
        "subject": subject,
        "data_root": str(Path(data_root).expanduser().resolve()),
        "workdir": str(work),
        "anatomy_session": anatomy_label,
        "batch_execution": dict(DEFAULT_BATCH_EXECUTION),
        "review": {"session_order": "needs_confirmation", "confirmed_by": None,},
        "sessions": sessions,
    }
    batch_path = work / "batch.yaml"
    _write_batch_files(batch_path, payload)
    return batch_path


def load_batch(path: Path) -> Dict[str, object]:
    batch_path = Path(path).expanduser().resolve()
    with batch_path.open("r", encoding="utf-8") as handle:
        payload = yaml.safe_load(handle)
    if not isinstance(payload, dict) or payload.get("schema_version") != 1:
        raise ValueError(f"invalid batch manifest: {batch_path}")
    sessions = payload.get("sessions")
    if not isinstance(sessions, list) or not sessions:
        raise ValueError(f"batch manifest has no sessions: {batch_path}")
    if any(not isinstance(item, dict) for item in sessions):
        raise ValueError(f"batch manifest contains an invalid session: {batch_path}")
    labels = [item.get("session") for item in sessions]
    expected_labels = [f"ses-{index:02d}" for index in range(1, len(sessions) + 1)]
    if labels != expected_labels:
        raise ValueError(
            "batch sessions must remain in chronological ses-01... order; "
            "rerun plan-batch instead of relabeling the manifest"
        )
    timestamps = [item.get("acquisition_time") for item in sessions]
    if any(not isinstance(value, str) or not value for value in timestamps):
        raise ValueError("batch session acquisition times are missing")
    if timestamps != sorted(timestamps) or len(set(timestamps)) != len(timestamps):
        raise ValueError("batch session acquisition times must be unique and ascending")
    if payload.get("anatomy_session") != PROTOCOL_ANATOMY_SESSION:
        raise ValueError(
            "batch anatomy_session must be ses-01 under the acquisition protocol"
        )
    if sessions[0].get("has_t1") is not True:
        raise ValueError("batch ses-01 must record an available T1w source")
    later_t1_sessions = [
        item["session"] for item in sessions[1:] if item.get("has_t1") is not False
    ]
    if later_t1_sessions:
        raise ValueError(
            "batch sessions after ses-01 must record has_t1=false: "
            + ", ".join(later_t1_sessions)
        )
    invalid_anatomy_sources = [
        item["session"]
        for item in sessions
        if item.get("anatomy_source_session") != PROTOCOL_ANATOMY_SESSION
    ]
    if invalid_anatomy_sources:
        raise ValueError(
            "all batch sessions must use ses-01 as anatomy_source_session: "
            + ", ".join(invalid_anatomy_sources)
        )
    first_runs = sessions[0].get("runs")
    if not isinstance(first_runs, list) or PROTOCOL_REGISTRATION_RUN not in first_runs:
        raise ValueError(
            "batch ses-01 must select run-01 to generate shared bbregister outputs"
        )
    return payload


def confirm_batch(path: Path, reviewer: str) -> Dict[str, object]:
    if not reviewer.strip():
        raise ValueError("batch reviewer must be non-empty")
    batch_path = Path(path).expanduser().resolve()
    payload = load_batch(batch_path)
    validate_batch_plan_artifacts(
        batch_path,
        payload,
        require_external_sources=True,
    )
    confirmed = 0
    for item in payload["sessions"]:
        config_path = Path(item["config"])
        config = PipelineConfig.from_file(config_path)
        data = copy.deepcopy(config.data)
        for parameter in data["review"]["parameters"].values():
            if parameter["status"] == "needs_confirmation":
                parameter["status"] = "confirmed"
                parameter["confirmed_by"] = reviewer
                confirmed += 1
        PipelineConfig.from_dict(data).save(config_path)
    payload["review"] = {
        "session_order": "confirmed",
        "confirmed_by": reviewer,
    }
    _write_batch_files(batch_path, payload)
    return {"batch": str(batch_path), "confirmed_parameters": confirmed}


def _attach_design(config_path: Path, design_path: Path) -> Dict[str, object]:
    config = PipelineConfig.from_file(config_path)
    manifest = json.loads(
        (config.session_workdir / "run_manifest.json").read_text(encoding="utf-8")
    )
    bold = [item for item in manifest["series"] if item.get("kind") == "bold"]
    counts = {
        item.get("file_count") for item in bold if item.get("file_count") is not None
    }
    volumes = next(iter(counts)) if len(counts) == 1 else None
    info = _inspect_design(design_path, len(bold), volumes)
    inferred = info["inferred_drop_last_trs"]
    status = (
        "auto_verified"
        if info["status"] == "auto_verified" and inferred is not None and inferred >= 0
        else "missing"
        if inferred is None and info["status"] != "conflict"
        else "conflict"
    )
    data = copy.deepcopy(config.data)
    if status != "auto_verified":
        data["glm"]["design"] = {
            "provider": "pending",
            "path": None,
            "run_axis": 1,
            "selected_run_indices": [int(run) - 1 for run in data["selection"]["runs"]],
            "drop_inactive_conditions": False,
        }
        data["glm"]["drop_last_trs"] = None
        data["review"]["parameters"]["/glm/design"] = {
            "source": "attach_design",
            "status": status,
            "value": info,
        }
        data["review"]["parameters"]["/glm/drop_last_trs"] = {
            "source": "dicom_volume_count_minus_design_rows",
            "status": status,
            "value": inferred,
        }
        data["review"]["notes"].append(
            f"Rejected design matrix and kept design pending: {design_path}."
        )
        PipelineConfig.from_dict(data).save(config_path)
        return {
            "status": status,
            "path": str(design_path),
            "info": info,
            "events_written": [],
        }
    data["glm"]["design"] = {
        "provider": "external_npy",
        "path": str(design_path),
        "run_axis": 1,
        "selected_run_indices": [int(run) - 1 for run in data["selection"]["runs"]],
        "drop_inactive_conditions": False,
    }
    data["glm"]["drop_last_trs"] = inferred
    data["beta_extraction"]["stimuli_per_run"] = info[
        "inferred_stimuli_per_run"
    ]
    data["review"]["parameters"]["/glm/design"] = {
        "source": "attach_design",
        "status": status,
        "value": info,
    }
    data["review"]["parameters"]["/glm/drop_last_trs"] = {
        "source": "dicom_volume_count_minus_design_rows",
        "status": status,
        "value": inferred,
    }
    data["review"]["notes"].append(f"Attached design matrix: {design_path}.")
    updated = PipelineConfig.from_dict(data)
    updated.save(config_path)
    subject = updated.data["selection"]["subjects"][0]
    session = updated.data["selection"]["sessions"][0]
    bids_session = Path(updated.data["outputs"]["bids_dir"]) / subject / session
    events = write_events_files(updated) if bids_session.is_dir() else []
    return {
        "status": status,
        "path": str(design_path),
        "info": info,
        "events_written": events,
    }


def attach_designs(batch: Path, design_root: Path) -> Dict[str, object]:
    batch_path = Path(batch).expanduser().resolve()
    payload = load_batch(batch_path)
    root = Path(design_root).expanduser().resolve()
    attached = []
    missing = []
    rejected = []
    for item in payload["sessions"]:
        session = item["session"]
        design = resolve_design_path(root, payload["subject"], session)
        if design is None:
            item["design_path"] = None
            item["design_status"] = "missing"
            missing.append(session)
            continue
        result = _attach_design(Path(item["config"]), design)
        item["design_path"] = str(design)
        item["design_status"] = result["status"]
        target = attached if result["status"] == "auto_verified" else rejected
        target.append({"session": session, **result})
    _write_batch_files(batch_path, payload)
    return {
        "batch": str(batch_path),
        "attached": attached,
        "missing_sessions": missing,
        "rejected": rejected,
    }


def run_batch(
    batch: Path,
    target_stage: str,
    continue_on_error: bool = False,
    force_stage: Optional[str] = None,
    sessions: Optional[Sequence[str]] = None,
    start_stage: Optional[str] = None,
) -> Dict[str, object]:
    stages = selected_stages(target_stage, start_stage)
    if force_stage and force_stage not in stages:
        raise ValueError(
            f"force stage {force_stage!r} is not selected by target "
            f"{target_stage!r} and start {start_stage!r}"
        )
    batch_path = Path(batch).expanduser().resolve()
    payload = load_batch(batch_path)
    validate_batch_plan_artifacts(batch_path, payload)
    if payload.get("review", {}).get("session_order") != "confirmed":
        raise ValueError(
            "batch session order is not confirmed; run confirm-batch first"
        )
    chronological = [str(item["session"]) for item in payload["sessions"]]
    if sessions is None:
        requested = list(chronological)
    else:
        normalized = set()
        for value in sessions:
            token = str(value).strip()
            if token.lower() == "all":
                normalized = set(chronological)
                break
            token = token.removeprefix("ses-")
            if not token.isdigit() or int(token) < 1:
                raise ValueError(f"invalid session label: {value!r}")
            normalized.add(f"ses-{int(token):02d}")
        if not normalized:
            raise ValueError("at least one batch session must be selected")
        missing = sorted(normalized.difference(chronological))
        if missing:
            raise ValueError(
                "requested sessions are absent from the batch: "
                + ", ".join(missing)
            )
        requested = [session for session in chronological if session in normalized]
    selected_items = [
        item for item in payload["sessions"] if item["session"] in requested
    ]
    results = []
    for item in selected_items:
        config = PipelineConfig.from_file(item["config"])
        orchestrator = Orchestrator(config)
        run_id = f"{payload['subject']}-{item['session']}"
        try:
            identifier = orchestrator.run(
                target_stage=target_stage,
                start_stage=start_stage,
                run_id=run_id,
                force_stage=force_stage,
            )
            results.append(
                {
                    "session": item["session"],
                    "run_id": identifier,
                    "status": "completed",
                }
            )
        except Exception as error:
            results.append(
                {
                    "session": item["session"],
                    "run_id": run_id,
                    "status": "failed",
                    "error": str(error),
                }
            )
            if not continue_on_error:
                break
        finally:
            orchestrator.close()
    report = {
        "batch": str(batch_path),
        "requested_sessions": requested,
        "start_stage": start_stage,
        "target_stage": target_stage,
        "force_stage": force_stage,
        "results": results,
        "valid": len(results) == len(selected_items)
        and all(item["status"] == "completed" for item in results),
    }
    _json_dump(batch_path.with_name(f"batch_run_{target_stage}.json"), report)
    if not report["valid"] and not continue_on_error:
        failed = next(item for item in results if item["status"] == "failed")
        raise RuntimeError(f"batch stopped at {failed['session']}: {failed['error']}")
    return report
