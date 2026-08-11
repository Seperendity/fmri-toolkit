"""Finalize dcm2bids output into a validator-ready raw BIDS dataset."""

from __future__ import annotations

import json
import shutil
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import numpy as np

from .bids_resolver import BidsResolver, parse_bids_file
from .config import PipelineConfig
from .design import load_design_array


SENSITIVE_SIDECAR_FIELDS = {
    "AccessionNumber",
    "AcquisitionDate",
    "AcquisitionDateTime",
    "AcquisitionTime",
    "ContentDate",
    "ContentTime",
    "DeviceSerialNumber",
    "InstitutionAddress",
    "InstitutionName",
    "InstitutionalDepartmentName",
    "OperatorsName",
    "PatientAddress",
    "PatientBirthDate",
    "PatientID",
    "PatientName",
    "PatientTelephoneNumbers",
    "PerformingPhysicianName",
    "ProcedureStepDescription",
    "ReferringPhysicianName",
    "SeriesDate",
    "SeriesTime",
    "StationName",
    "StudyDate",
    "StudyDescription",
    "StudyID",
    "StudyTime",
}


def _read_json(path: Path) -> Dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)


def _write_text_if_changed(path: Path, content: str) -> None:
    if path.is_file() and path.read_text(encoding="utf-8") == content:
        return
    path.write_text(content, encoding="utf-8")


def _sidecar(path: Path) -> Path:
    return path.with_name(path.name[:-7] + ".json")


def sanitize_bids_metadata(
    metadata: Mapping[str, Any],
) -> Tuple[Dict[str, Any], List[str]]:
    """Remove sensitive fields using the same policy for staging and finalization."""
    sanitized = dict(metadata)
    removed = sorted(
        field for field in SENSITIVE_SIDECAR_FIELDS if field in sanitized
    )
    for field in removed:
        sanitized.pop(field)
    return sanitized, removed


def _sanitize_bids_json(root: Path) -> Dict[str, int]:
    removed: Dict[str, int] = {}
    for path in sorted(root.rglob("*.json")):
        metadata = _read_json(path)
        sanitized, removed_fields = sanitize_bids_metadata(metadata)
        for field in removed_fields:
            removed[field] = removed.get(field, 0) + 1
        if removed_fields:
            _write_json(path, sanitized)
    return removed


def _remove_conversion_scratch(root: Path) -> bool:
    """Remove dcm2bids scratch data that may encode source metadata in names."""
    scratch = root / "tmp_dcm2bids"
    if not scratch.exists() and not scratch.is_symlink():
        return False
    if scratch.is_symlink() or scratch.is_file():
        scratch.unlink()
    else:
        shutil.rmtree(scratch)
    return True


def write_events_files(
    config: PipelineConfig, resolver: Optional[BidsResolver] = None
) -> List[str]:
    if config.design_pending:
        return []
    resolver = resolver or BidsResolver(config.data["outputs"]["bids_dir"])
    design_config = config.data["glm"]["design"]
    array = load_design_array(design_config["path"])
    if array.ndim == 4 and array.shape[0] == 1:
        design_runs = array[0]
    elif array.ndim == 3:
        design_runs = array
    else:
        raise ValueError(f"unsupported design shape for BIDS events: {array.shape}")
    subject = config.data["selection"]["subjects"][0]
    session = config.data["selection"]["sessions"][0]
    task = config.data["selection"]["tasks"][0]
    bold_files = resolver.query(
        subject=subject, session=session, datatype="func", suffix="bold", task=task,
    )
    duration = float(config.data["glm"]["stimdur"])
    event_paths: List[str] = []
    used_indices = set()
    for bold in bold_files:
        run_label = parse_bids_file(bold).entities.get("run")
        if run_label is None or not run_label.isdigit() or int(run_label) < 1:
            raise ValueError(f"BOLD file has no positive numeric run entity: {bold}")
        design_index = int(run_label) - 1
        if design_index >= design_runs.shape[0]:
            raise ValueError(
                f"BIDS run-{run_label} maps to design index {design_index}, "
                f"but the design has only {design_runs.shape[0]} runs"
            )
        if design_index in used_indices:
            raise ValueError(
                f"multiple BOLD files map to design run index {design_index}"
            )
        used_indices.add(design_index)
        sidecar = _read_json(_sidecar(bold))
        tr = float(sidecar["RepetitionTime"])
        design = np.asarray(design_runs[design_index])
        if not np.isfinite(design).all():
            raise ValueError(f"design run {design_index} contains NaN or Inf")
        if not np.isin(design, (0, 1)).all():
            raise ValueError(f"design run {design_index} is not binary")
        if np.any(np.count_nonzero(design, axis=1) > 1):
            raise ValueError(
                f"design run {design_index} has multiple active conditions in one TR"
            )
        rows, conditions = np.nonzero(design)
        events = bold.with_name(bold.name[:-12] + "_events.tsv")
        lines = ["onset\tduration\ttrial_type\n"]
        lines.extend(
            f"{row * tr:.6f}\t{duration:.6f}\tcondition-{condition + 1:04d}\n"
            for row, condition in zip(rows.tolist(), conditions.tolist())
        )
        _write_text_if_changed(events, "".join(lines))
        event_paths.append(str(events))
    return event_paths


def finalize_bids_dataset(config: PipelineConfig) -> Dict[str, Any]:
    """Add required dataset metadata and task/fieldmap sidecar fields.

    dcm2bids creates a scratch tree whose file names and logs can contain source
    metadata. Finalization removes it before producing the validator-ready tree.
    """
    root = Path(config.data["outputs"]["bids_dir"])
    if not root.is_dir():
        raise FileNotFoundError(f"BIDS output does not exist: {root}")
    subject = config.data["selection"]["subjects"][0]
    session = config.data["selection"]["sessions"][0]
    task = config.data["selection"]["tasks"][0]
    scratch_removed = _remove_conversion_scratch(root)
    resolver = BidsResolver(root)
    removed_fields = _sanitize_bids_json(root)

    dataset_description = {
        "Name": config.data["dataset"]["id"],
        "BIDSVersion": "1.9.0",
        "DatasetType": "raw",
        "GeneratedBy": [
            {
                "Name": "fmri-toolkit",
                "Description": "DICOM-to-BIDS conversion and metadata finalization",
            }
        ],
    }
    authors = config.data["dataset"].get("authors", [])
    if authors:
        dataset_description["Authors"] = list(authors)
    _write_json(root / "dataset_description.json", dataset_description)
    _write_text_if_changed(
        root / "README",
        "# Raw MRI dataset\n\n"
        "This dataset was converted from a read-only DICOM source with fmri-toolkit. "
        "It contains session MRI data and visual-task BOLD runs. "
        "Task event timing is generated from the attached session design matrix "
        "when available. Conversion scratch files are "
        "removed during finalization because names and logs may reflect source metadata.\n",
    )
    (root / ".bidsignore").write_text("tmp_dcm2bids/\n", encoding="utf-8")

    bold_files = resolver.query(
        subject=subject, session=session, datatype="func", suffix="bold", task=task,
    )
    for bold in bold_files:
        path = _sidecar(bold)
        metadata = _read_json(path)
        metadata["TaskName"] = task
        _write_json(path, metadata)

    magnitude1 = resolver.one(
        subject=subject, session=session, datatype="fmap", suffix="magnitude1"
    )
    magnitude2 = resolver.one(
        subject=subject, session=session, datatype="fmap", suffix="magnitude2"
    )
    phasediff = resolver.one(
        subject=subject, session=session, datatype="fmap", suffix="phasediff"
    )
    echo_time1 = float(_read_json(_sidecar(magnitude1))["EchoTime"])
    echo_time2 = float(_read_json(_sidecar(magnitude2))["EchoTime"])
    phase_path = _sidecar(phasediff)
    phase_metadata = _read_json(phase_path)
    phase_metadata["EchoTime1"] = min(echo_time1, echo_time2)
    phase_metadata["EchoTime2"] = max(echo_time1, echo_time2)
    phase_metadata["IntendedFor"] = [
        f"ses-{session.removeprefix('ses-')}/func/{bold.name}" for bold in bold_files
    ]
    _write_json(phase_path, phase_metadata)

    event_paths = write_events_files(config, resolver)
    json_artifacts = [str(path) for path in sorted(root.rglob("*.json"))]
    return {
        "dataset_description": str(root / "dataset_description.json"),
        "readme": str(root / "README"),
        "bidsignore": str(root / ".bidsignore"),
        "json_artifacts": json_artifacts,
        "bold_sidecars_updated": len(bold_files),
        "events_written": event_paths,
        "echo_time1": min(echo_time1, echo_time2),
        "echo_time2": max(echo_time1, echo_time2),
        "temporary_tree_removed": scratch_removed,
        "temporary_tree_absent": not (root / "tmp_dcm2bids").exists(),
        "sidecar_fields_removed": removed_fields,
    }
