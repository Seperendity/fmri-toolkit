"""DICOM/BIDS discovery and initial pipeline plan generation."""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import uuid

import nibabel as nib
import numpy as np
from nibabel.filebasedimages import ImageFileError
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Union

from .bids_finalize import sanitize_bids_metadata
from .commands import CommandRunner
from .config import (
    DEFAULT_FREESURFER_HOME,
    DEFAULT_FSL_DIR,
    DEFAULT_SUBJECTS_DIR,
    PipelineConfig,
)
from .design import load_design_array
from .runtime import file_sha256


@dataclass(frozen=True)
class DicomSeries:
    series_number: int
    description: str
    protocol: str
    modality: str
    kind: str
    json_path: str
    source_dir: Optional[str]
    file_count: Optional[int]
    repetition_time: Optional[float]
    echo_time: Optional[float]
    effective_echo_spacing: Optional[float]
    phase_encoding_direction: Optional[str]
    slice_timing_count: int


def _environment_path(name: str, default: str) -> str:
    value = os.environ.get(name) or default
    return str(Path(value).expanduser().resolve())


def classify_series(metadata: Dict[str, Any]) -> str:
    description = str(metadata.get("SeriesDescription", "")).lower()
    image_type = {str(item).upper() for item in metadata.get("ImageType", [])}
    if "t1" in description and metadata.get("MRAcquisitionType") == "3D":
        return "t1w"
    if "task" in description and metadata.get("Modality") == "MR":
        return "bold"
    if "field" in description or "fmap" in description:
        if "P" in image_type:
            return "phasediff"
        echo = metadata.get("EchoNumber")
        if echo == 1:
            return "magnitude1"
        if echo == 2:
            return "magnitude2"
        return "fieldmap"
    return "other"


def _normalize(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.lower())


def _source_directory(
    root: Path, description: str, series_number: int
) -> Optional[Path]:
    candidates = sorted(path for path in root.iterdir() if path.is_dir())
    desc_key = _normalize(description)
    description_matches = [
        path for path in candidates if desc_key and desc_key in _normalize(path.name)
    ]
    series_pattern = re.compile(rf"(?<!\d)0*{series_number}(?!\d)")
    numbered_matches = [
        path for path in description_matches if series_pattern.search(path.name)
    ]
    if len(numbered_matches) == 1:
        return numbered_matches[0]
    if len(description_matches) == 1:
        return description_matches[0]
    return None


def load_series(
    probe_dir: Union[Path, str], source_root: Optional[Union[Path, str]] = None
) -> List[DicomSeries]:
    root = Path(source_root).resolve() if source_root else None
    series: List[DicomSeries] = []
    for sidecar in sorted(Path(probe_dir).glob("*.json")):
        with sidecar.open("r", encoding="utf-8") as handle:
            metadata = json.load(handle)
        description = str(metadata.get("SeriesDescription", ""))
        number = int(metadata.get("SeriesNumber", -1))
        source = _source_directory(root, description, number) if root else None
        file_count = None
        if source:
            file_count = sum(1 for path in source.iterdir() if path.is_file())
        series.append(
            DicomSeries(
                series_number=number,
                description=description,
                protocol=str(metadata.get("ProtocolName", "")),
                modality=str(metadata.get("Modality", "")),
                kind=classify_series(metadata),
                json_path=str(sidecar.resolve()),
                source_dir=str(source.resolve()) if source else None,
                file_count=file_count,
                repetition_time=metadata.get("RepetitionTime"),
                echo_time=metadata.get("EchoTime"),
                effective_echo_spacing=metadata.get("EffectiveEchoSpacing"),
                phase_encoding_direction=metadata.get("PhaseEncodingDirection"),
                slice_timing_count=len(metadata.get("SliceTiming", [])),
            )
        )
    return series


def discover_dicom(
    source_root: Union[Path, str], probe_dir: Union[Path, str], runner: CommandRunner,
) -> List[DicomSeries]:
    source = Path(source_root).expanduser().resolve()
    output = Path(probe_dir).expanduser().resolve()
    if not source.is_dir():
        raise FileNotFoundError(f"DICOM source does not exist: {source}")
    output.mkdir(parents=True, exist_ok=True)
    sidecars = list(output.glob("*.json"))
    if not sidecars:
        runner.run(
            [
                "dcm2niix",
                "-b",
                "o",
                "-ba",
                "y",
                "-f",
                "series_%s_%p",
                "-o",
                str(output),
                str(source),
            ]
        )
    return load_series(output, source)


def _single_consistent(series: Iterable[DicomSeries], field: str) -> Any:
    values = {
        getattr(item, field) for item in series if getattr(item, field) is not None
    }
    return next(iter(values)) if len(values) == 1 else None


def write_dcm2bids_config(path: Union[Path, str]) -> Path:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "descriptions": [
            {
                "datatype": "anat",
                "suffix": "T1w",
                "criteria": {"SeriesDescription": "*t1*"},
            },
            {
                "datatype": "fmap",
                "suffix": "magnitude1",
                "criteria": {"SidecarFilename": "*_e1.json"},
            },
            {
                "datatype": "fmap",
                "suffix": "magnitude2",
                "criteria": {"SidecarFilename": "*_e2.json"},
            },
            {
                "datatype": "fmap",
                "suffix": "phasediff",
                "criteria": {"SidecarFilename": "*_ph.json"},
            },
            {
                "datatype": "func",
                "suffix": "bold",
                "custom_entities": "task-visual",
                "criteria": {"SeriesDescription": "TASK*"},
                "sidecar_changes": {"TaskName": "visual"},
            },
        ]
    }
    with destination.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2)
    return destination


def _external_t1_sidecar(path: Path) -> Path:
    if not path.name.endswith(".nii.gz"):
        raise ValueError(
            "external T1 must be a gzip-compressed NIfTI file ending in .nii.gz"
        )
    return path.with_name(path.name[:-7] + ".json")


def _copy_verified(source: Path, destination: Path, expected_sha256: str) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if (
            destination.is_symlink()
            or not destination.is_file()
            or file_sha256(destination) != expected_sha256
        ):
            raise FileExistsError(
                f"refusing to overwrite staged external T1 artifact: {destination}"
            )
        return
    temporary = destination.with_name(f".{destination.name}.tmp-{uuid.uuid4().hex}")
    try:
        shutil.copy2(source, temporary)
        if file_sha256(temporary) != expected_sha256:
            raise OSError(f"external T1 copy verification failed: {source}")
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)


def _write_verified_bytes(destination: Path, content: bytes) -> str:
    expected_sha256 = hashlib.sha256(content).hexdigest()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if (
            destination.is_symlink()
            or not destination.is_file()
            or file_sha256(destination) != expected_sha256
        ):
            raise FileExistsError(
                f"refusing to overwrite staged external T1 artifact: {destination}"
            )
        return expected_sha256
    temporary = destination.with_name(f".{destination.name}.tmp-{uuid.uuid4().hex}")
    try:
        temporary.write_bytes(content)
        if file_sha256(temporary) != expected_sha256:
            raise OSError(
                f"external T1 sidecar write verification failed: {destination}"
            )
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)
    return expected_sha256


def stage_external_t1(
    source: Union[Path, str],
    *,
    bids_dir: Union[Path, str],
    subject: str,
    session: str,
) -> Dict[str, object]:
    """Validate and copy an explicitly selected T1 into an isolated BIDS tree."""
    source_path = Path(source).expanduser().resolve()
    if not source_path.is_file():
        raise FileNotFoundError(f"external T1 does not exist: {source_path}")
    source_sidecar = _external_t1_sidecar(source_path)
    if not source_sidecar.is_file():
        raise FileNotFoundError(
            f"external T1 JSON sidecar does not exist: {source_sidecar}"
        )
    try:
        metadata = json.loads(source_sidecar.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError, UnicodeDecodeError) as error:
        raise ValueError(
            f"external T1 JSON sidecar is invalid: {source_sidecar}"
        ) from error
    if not isinstance(metadata, dict):
        raise ValueError(
            f"external T1 JSON sidecar must contain an object: {source_sidecar}"
        )
    try:
        image = nib.load(str(source_path))
        voxel_data = np.asanyarray(image.dataobj)
    except (EOFError, ImageFileError, OSError, ValueError) as error:
        raise ValueError(
            f"external T1 is not a readable NIfTI image: {source_path}"
        ) from error
    if len(image.shape) != 3 or any(int(size) < 1 for size in image.shape):
        raise ValueError(f"external T1 must be a non-empty 3D image: {source_path}")
    if voxel_data.shape != image.shape:
        raise ValueError(f"external T1 voxel data shape is invalid: {source_path}")
    if image.affine.shape != (4, 4) or not np.isfinite(image.affine).all():
        raise ValueError(f"external T1 affine must be finite: {source_path}")
    del voxel_data

    source_sha256 = file_sha256(source_path)
    source_sidecar_sha256 = file_sha256(source_sidecar)
    sanitized_metadata, removed_fields = sanitize_bids_metadata(metadata)
    staged_sidecar_content = json.dumps(
        sanitized_metadata, indent=2, ensure_ascii=False
    ).encode("utf-8")
    target_dir = Path(bids_dir).expanduser().resolve() / subject / session / "anat"
    target = target_dir / f"{subject}_{session}_T1w.nii.gz"
    target_sidecar = target_dir / f"{subject}_{session}_T1w.json"
    if source_path == target or source_sidecar == target_sidecar:
        raise ValueError(
            "external T1 source must be outside the isolated BIDS destination"
        )
    _copy_verified(source_path, target, source_sha256)
    staged_sidecar_sha256 = _write_verified_bytes(
        target_sidecar, staged_sidecar_content
    )
    return {
        "kind": "external_t1",
        "path": str(source_path),
        "sidecar_path": str(source_sidecar),
        "staged_path": str(target),
        "staged_sidecar_path": str(target_sidecar),
        "sha256": source_sha256,
        "source_sidecar_sha256": source_sidecar_sha256,
        "staged_sidecar_sha256": staged_sidecar_sha256,
        "sidecar_fields_removed": removed_fields,
        "shape": [int(size) for size in image.shape],
        "selected": True,
        "reason": (
            "explicitly provided for this participant; identity requires confirmation"
        ),
    }


def _canonical_bids_label(value: str, prefix: str) -> str:
    label = value.removeprefix(f"{prefix}-")
    if not label or not re.fullmatch(r"[A-Za-z0-9]+", label):
        raise ValueError(f"invalid BIDS {prefix} label: {value!r}")
    return f"{prefix}-{label}"


def _normalize_run_labels(values: Iterable[str]) -> List[str]:
    labels = []
    for value in values:
        text = str(value).removeprefix("run-")
        if not text.isdigit() or int(text) < 1 or int(text) > 99:
            raise ValueError(f"invalid run label: {value!r}")
        labels.append(f"{int(text):02d}")
    if len(set(labels)) != len(labels):
        raise ValueError("selected runs must not contain duplicates")
    return labels


def _inspect_design(
    path: Path, detected_runs: int, dicom_volumes: Optional[int]
) -> Dict[str, Any]:
    result: Dict[str, Any] = {
        "status": "missing",
        "shape": None,
        "runs": None,
        "timepoints": None,
        "conditions": None,
        "events_per_run": None,
        "inferred_stimuli_per_run": None,
        "issues": [],
        "inferred_drop_last_trs": None,
    }
    if not path.is_file():
        result["issues"].append("design file does not exist")
        return result
    try:
        array = load_design_array(path)
    except (OSError, ValueError) as error:
        result["status"] = "conflict"
        result["issues"].append(f"cannot load design: {error}")
        return result
    result["shape"] = list(array.shape)
    if array.ndim == 4 and array.shape[0] == 1:
        runs = array[0]
    elif array.ndim == 3:
        runs = array
    else:
        result["status"] = "conflict"
        result["issues"].append("unsupported design shape")
        return result
    result["runs"] = int(runs.shape[0])
    result["timepoints"] = int(runs.shape[1])
    result["conditions"] = int(runs.shape[2])
    events_per_run = [int(np.count_nonzero(run)) for run in runs]
    result["events_per_run"] = events_per_run
    if events_per_run and len(set(events_per_run)) == 1 and events_per_run[0] > 0:
        result["inferred_stimuli_per_run"] = events_per_run[0]
    elif not events_per_run or any(events <= 0 for events in events_per_run):
        result["issues"].append("each design run must contain at least one event")
    else:
        result["issues"].append(
            "design runs have inconsistent event counts; configure a uniform paradigm"
        )
    if runs.shape[0] != detected_runs:
        result["issues"].append(
            f"design has {runs.shape[0]} runs but DICOM discovery found {detected_runs}"
        )
    if not np.isfinite(runs).all():
        result["issues"].append("design contains NaN or Inf")
    if not np.isin(runs, (0, 1)).all():
        result["issues"].append("design is not binary")
    if np.any(np.count_nonzero(runs, axis=2) > 1):
        result["issues"].append("design has overlapping conditions within a TR")
    if dicom_volumes is not None:
        result["inferred_drop_last_trs"] = dicom_volumes - int(runs.shape[1])
        if result["inferred_drop_last_trs"] < 0:
            result["issues"].append(
                "design has more timepoints than the detected BOLD volumes"
            )
    result["status"] = "auto_verified" if not result["issues"] else "conflict"
    return result


def build_sample_plan(
    *,
    source_root: Union[Path, str],
    workdir: Union[Path, str],
    subject: str,
    session: str,
    design_path: Optional[Union[Path, str]],
    series: List[DicomSeries],
    selected_runs: List[str],
    dataset_id: Optional[str] = None,
    authors: Optional[List[str]] = None,
    freesurfer_subject: Optional[str] = None,
    external_t1: Optional[Union[Path, str]] = None,
    shared_anatomy: Optional[Mapping[str, str]] = None,
    slice_timing_file: Optional[Union[Path, str]] = None,
) -> PipelineConfig:
    root = Path(source_root).expanduser().resolve()
    subject = _canonical_bids_label(subject, "sub")
    session = _canonical_bids_label(session, "ses")
    selected_runs = _normalize_run_labels(selected_runs)
    work = Path(workdir).expanduser().resolve()
    raw_t1_count = sum(item.kind == "t1w" for item in series)
    if external_t1 is not None and shared_anatomy is not None:
        raise ValueError("external T1 cannot be combined with shared anatomy")
    if external_t1 is not None and raw_t1_count:
        raise ValueError(
            "external T1 conflicts with a T1w series discovered in the DICOM source"
        )
    bold = sorted(
        (item for item in series if item.kind == "bold"),
        key=lambda item: item.series_number,
    )
    unavailable = [run for run in selected_runs if int(run) > len(bold)]
    if unavailable:
        raise ValueError(
            f"selected runs are not present in the {len(bold)} discovered BOLD series: "
            + ", ".join(unavailable)
        )
    fmap_echoes = sorted(
        item.echo_time
        for item in series
        if item.kind.startswith("magnitude") and item.echo_time
    )
    delta_te_ms = (
        (fmap_echoes[-1] - fmap_echoes[0]) * 1000 if len(fmap_echoes) >= 2 else None
    )
    tr = _single_consistent(bold, "repetition_time")
    echo_spacing = _single_consistent(bold, "effective_echo_spacing")
    phase_encoding = _single_consistent(bold, "phase_encoding_direction")
    slice_counts = {item.slice_timing_count for item in bold if item.slice_timing_count}
    bold_file_counts = {item.file_count for item in bold if item.file_count is not None}
    all_bold_sources_matched = bool(bold) and all(
        item.source_dir is not None and item.file_count is not None for item in bold
    )
    dicom_volumes = (
        next(iter(bold_file_counts))
        if all_bold_sources_matched and len(bold_file_counts) == 1
        else None
    )
    design_file = (
        Path(design_path).expanduser().resolve() if design_path is not None else None
    )
    design_info = (
        _inspect_design(design_file, len(bold), dicom_volumes)
        if design_file is not None
        else {
            "status": "missing",
            "shape": None,
            "runs": None,
            "timepoints": None,
            "conditions": None,
            "events_per_run": None,
            "inferred_stimuli_per_run": None,
            "issues": ["design matrix is pending"],
            "inferred_drop_last_trs": None,
        }
    )
    inferred_drop = design_info["inferred_drop_last_trs"]
    inferred_stimuli_per_run = design_info["inferred_stimuli_per_run"]

    dcm_config = work / "dcm2bids_config.json"
    write_dcm2bids_config(dcm_config)
    additional_sources = []
    if external_t1:
        additional_sources.append(
            stage_external_t1(
                external_t1,
                bids_dir=work / "bids",
                subject=subject,
                session=session,
            )
        )

    outputs = {
        "workdir": str(work),
        "bids_dir": str(work / "bids"),
        "preproc_dir": str(work / "preproc"),
        "glm_dir": str(work / "glm"),
        "surface_dir": str(work / "surface"),
        "masked_beta_dir": str(work / "masked_betas"),
        "qc_dir": str(work / "qc"),
        "logs_dir": str(work / "logs"),
        "state_db": str(work / "state.sqlite"),
    }
    fsl_dir = _environment_path("FSLDIR", DEFAULT_FSL_DIR)
    freesurfer_home = _environment_path("FREESURFER_HOME", DEFAULT_FREESURFER_HOME)
    subjects_dir = _environment_path("SUBJECTS_DIR", DEFAULT_SUBJECTS_DIR)
    data: Dict[str, Any] = {
        "schema_version": 1,
        "dataset": {
            "id": dataset_id or f"{subject}_{session}",
            "authors": list(authors or []),
            "input_type": "dicom",
            "root": str(root),
            "additional_sources": additional_sources,
        },
        "outputs": outputs,
        "selection": {
            "subjects": [subject],
            "sessions": [session],
            "tasks": ["visual"],
            "runs": selected_runs,
            "exclude": [],
        },
        "conversion": {
            "enabled": True,
            "overwrite": False,
            "command": "dcm2bids",
            "dcm2bids_config": str(dcm_config),
            "series_rules": [],
        },
        "anatomical": {
            "t1_selector": (
                dict(shared_anatomy)
                if shared_anatomy is not None
                else {"strategy": "same_session_first_valid"}
            ),
            "bet_fraction": 0.5,
            "wm_threshold": 0.5,
            "gm_threshold": 0.4,
        },
        "preprocessing": {
            "slice_timing": (
                {
                    "mode": "fixed_file",
                    "path": str(Path(slice_timing_file).expanduser().resolve()),
                }
                if slice_timing_file is not None
                else {"mode": "from_bids"}
            ),
            "dummy_scans": 0,
            "distortion_correction": "siemens_phasediff",
            "fieldmap_delta_te_ms": round(delta_te_ms, 6)
            if delta_te_ms is not None
            else None,
            "output_voxel_size": [2.0, 2.0, 2.0],
            "max_parallel_runs": 1,
        },
        "glm": {
            "mode": "surface_first",
            "hemispheres": ["lh", "rh"],
            "fallback_model": "typeb_if_typed_missing",
            "design": {
                "provider": "external_npy" if design_file is not None else "pending",
                "path": str(design_file) if design_file is not None else None,
                "run_axis": 1,
                "selected_run_indices": [int(run_id) - 1 for run_id in selected_runs],
                "drop_inactive_conditions": False,
            },
            "stimdur": 3.0,
            "drop_last_trs": inferred_drop,
            "options": {
                "wantlibrary": True,
                "wantglmdenoise": True,
                "wantfracridge": True,
            },
        },
        "freesurfer": {
            "mode": "existing",
            "subjects_dir": subjects_dir,
            "subject_mapping": (
                {subject: freesurfer_subject} if freesurfer_subject else {}
            ),
        },
        "surface": {
            "space": "fsaverage5",
            "smoothing_fwhm": 4.0,
            "mask": str(
                Path(subjects_dir) / "fsaverage5/label/{hemi}.nsdgeneral.mgz"
            ),
            "functional_projection": {
                "interpolation": "trilin",
                "projection_fraction": 0.5,
                "cortex_only": True,
                "smooth_before_glm": False,
            },
            "filename_style": "legacy_underscore",
        },
        "beta_extraction": {
            "stimuli_per_run": inferred_stimuli_per_run or 105,
            # Keeping every trial is the safe default. Historical paradigms that
            # include a periodic button-press trial must opt in explicitly.
            "remove_every_n": None,
            "start_stim_idx": 0,
        },
        "execution": {
            "runner": "local",
            "fsl_dir": fsl_dir,
            "freesurfer_home": freesurfer_home,
            "max_cpus": 4,
            "max_memory_gb": 64,
            "overwrite": False,
        },
        "overrides": [],
        "review": {
            "parameters": {
                "/selection/subjects": {
                    "source": "cli_argument",
                    "status": "needs_confirmation",
                },
                "/selection/runs": {
                    "source": "dicom_series_number_order",
                    "status": "needs_confirmation",
                },
                "/conversion/dicom_series_directories": {
                    "source": "dicom_directory_matching",
                    "status": "auto_verified"
                    if all_bold_sources_matched
                    else "missing",
                },
                "/conversion/dicom_volume_counts": {
                    "source": "dicom_directory_file_counts",
                    "status": (
                        "auto_verified"
                        if dicom_volumes is not None
                        else "missing"
                        if not all_bold_sources_matched
                        else "conflict"
                    ),
                    "value": sorted(bold_file_counts),
                },
                "/glm/design": {
                    "source": "design_npy_inspection",
                    "status": design_info["status"],
                    "value": design_info,
                },
                "/glm/drop_last_trs": {
                    "source": "dicom_volume_count_minus_design_rows",
                    "status": (
                        "auto_verified"
                        if inferred_drop is not None and inferred_drop >= 0
                        else "missing"
                        if inferred_drop is None
                        else "conflict"
                    ),
                    "value": inferred_drop,
                },
                f"/freesurfer/subject_mapping/{subject}": {
                    "source": "cli_argument" if freesurfer_subject else "not_provided",
                    "status": "confirmed" if freesurfer_subject else "missing",
                },
                "/preprocessing/repetition_time": {
                    "source": "dicom_metadata",
                    "status": "auto_verified" if tr else "missing",
                    "value": tr,
                },
                "/preprocessing/slice_timing": {
                    "source": (
                        "fixed_file" if slice_timing_file is not None else "dicom_metadata"
                    ),
                    "status": (
                        "needs_confirmation"
                        if slice_timing_file is not None
                        else "auto_verified"
                        if len(slice_counts) == 1
                        else "conflict"
                    ),
                    "value": (
                        str(Path(slice_timing_file).expanduser().resolve())
                        if slice_timing_file is not None
                        else sorted(slice_counts)
                    ),
                },
                "/preprocessing/effective_echo_spacing": {
                    "source": "dicom_metadata",
                    "status": "auto_verified" if echo_spacing else "missing",
                    "value": echo_spacing,
                },
                "/preprocessing/phase_encoding_direction": {
                    "source": "dicom_metadata",
                    "status": "auto_verified" if phase_encoding else "missing",
                    "value": phase_encoding,
                },
                "/preprocessing/fieldmap_delta_te_ms": {
                    "source": "dicom_echo_times",
                    "status": "auto_verified" if delta_te_ms is not None else "missing",
                },
                "/glm/stimdur": {
                    "source": "repository_default",
                    "status": "needs_confirmation",
                },
            },
            "notes": [
                f"DICOM discovery found {len(bold)} BOLD series; selected runs: {', '.join(selected_runs)}.",
                (
                    f"Consistent DICOM files per BOLD series: {dicom_volumes}."
                    if dicom_volumes is not None
                    else "BOLD source-directory counts are missing or inconsistent."
                ),
                (
                    f"Design shape: {design_info['shape']}; inferred drop_last_trs: "
                    f"{inferred_drop}; inferred stimuli_per_run: "
                    f"{inferred_stimuli_per_run}."
                ),
            ],
            "candidates": additional_sources,
        },
    }
    if shared_anatomy is not None:
        data["review"]["parameters"]["/anatomical/shared_source"] = {
            "source": "batch_anatomy_session",
            "status": "needs_confirmation",
            "value": dict(shared_anatomy),
        }
        data["review"]["notes"].append(
            "T1 and anatomical derivatives are shared from "
            f"{shared_anatomy['source_session']}; field-map processing remains session-specific."
        )
    if additional_sources:
        external = additional_sources[0]
        data["review"]["parameters"]["/anatomical/external_t1"] = {
            "source": "cli_argument",
            "status": "needs_confirmation",
            "value": {
                "source_path": external["path"],
                "staged_path": external["staged_path"],
                "sha256": external["sha256"],
                "source_sidecar_sha256": external["source_sidecar_sha256"],
                "staged_sidecar_sha256": external["staged_sidecar_sha256"],
                "sidecar_fields_removed": external[
                    "sidecar_fields_removed"
                ],
            },
        }
        data["review"]["notes"].append(
            "External T1 was copied into the isolated BIDS tree; confirm that it "
            "belongs to the selected participant."
        )
    return PipelineConfig.from_dict(data)


def manifest_payload(
    series: List[DicomSeries], selected_runs: List[str]
) -> Dict[str, Any]:
    bold = sorted(
        (item for item in series if item.kind == "bold"),
        key=lambda item: item.series_number,
    )
    return {
        "series": [asdict(item) for item in series],
        "run_mapping": [
            {
                "run": f"{index:02d}",
                "series_number": item.series_number,
                "series_description": item.description,
                "selected": f"{index:02d}" in selected_runs,
            }
            for index, item in enumerate(bold, start=1)
        ],
    }
