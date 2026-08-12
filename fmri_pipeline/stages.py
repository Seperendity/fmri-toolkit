"""Deterministic adapters for each processing stage."""

from __future__ import annotations

import json
import pickle
import shutil
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence

import nibabel as nib
import numpy as np

from .bids_resolver import BidsResolver
from .bids_finalize import finalize_bids_dataset, write_events_files
from .commands import CommandRunner
from .config import ConfigError, PipelineConfig
from .design import (
    chronological_condition_indices,
    load_design_condition_ids,
    load_design_runs,
    remove_inactive_conditions,
    stimuli_per_run_counts,
    trial_keep_mask,
    validate_design_alignment,
)
from .protocol import (
    PROTOCOL_REGISTRATION_RUN,
    PROTOCOL_REGISTRATION_SESSION,
)
from .qc import write_preprocessing_qc_report
from .runtime import atomic_write_text_if_changed
from .state import StateStore


LEGACY_GLM_TR_SECONDS = 1.5


@dataclass
class StageContext:
    config: PipelineConfig
    runner: CommandRunner
    state: StateStore
    run_id: str
    target_stage: str = "validate_design"
    current_stage: Optional[str] = None
    force_stage: Optional[str] = None
    rebuild_stage: Optional[str] = None

    @property
    def overwrite(self) -> bool:
        return bool(
            self.config.data["execution"]["overwrite"]
            or (
                self.current_stage == "convert_bids"
                and self.config.data["conversion"]["overwrite"]
            )
            or (self.force_stage is not None and self.current_stage == self.force_stage)
            or (
                self.rebuild_stage is not None
                and self.current_stage == self.rebuild_stage
            )
        )

    @property
    def outputs(self) -> Dict[str, str]:
        return self.config.data["outputs"]

    @property
    def subject(self) -> str:
        return self.config.data["selection"]["subjects"][0]

    @property
    def session(self) -> str:
        return self.config.data["selection"]["sessions"][0]

    @property
    def subject_label(self) -> str:
        return self.subject.removeprefix("sub-")

    @property
    def session_label(self) -> str:
        return self.session.removeprefix("ses-")

    @property
    def resolver(self) -> BidsResolver:
        return BidsResolver(self.outputs["bids_dir"])


def _write_json(path: Path, payload: object) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)
    return path


def _save_legacy_object_npy(path: Path, value: object) -> Path:
    """Write NumPy object metadata with the historical protocol-4 encoding."""
    array = np.asanyarray(value)
    with path.open("wb") as handle:
        np.lib.format.write_array_header_1_0(
            handle, np.lib.format.header_data_from_array_1_0(array)
        )
        pickle.dump(array, handle, protocol=4)
    return path


def _sidecar(path: Path) -> Path:
    name = (
        path.name[:-7] + ".json"
        if path.name.endswith(".nii.gz")
        else path.with_suffix(".json").name
    )
    return path.with_name(name)


def _t1_selector(ctx: StageContext) -> Dict[str, str]:
    return ctx.config.data["anatomical"]["t1_selector"]


def _processing_t1(ctx: StageContext) -> Path:
    selector = _t1_selector(ctx)
    if selector["strategy"] == "shared_session_preprocessed":
        return Path(selector["t1_path"])
    return ctx.resolver.one(
        subject=ctx.subject, session=ctx.session, datatype="anat", suffix="T1w"
    )


def _anatomy_preproc_dir(ctx: StageContext) -> Path:
    selector = _t1_selector(ctx)
    if selector["strategy"] == "shared_session_preprocessed":
        return Path(selector["preproc_dir"])
    return (
        Path(ctx.outputs["preproc_dir"]) / ctx.subject / ctx.session / "anat_fieldmap"
    )


def _session_fieldmap_dir(ctx: StageContext) -> Path:
    return (
        Path(ctx.outputs["preproc_dir"]) / ctx.subject / ctx.session / "anat_fieldmap"
    )


def _require(paths: Iterable[Path], label: str) -> List[Path]:
    result = list(paths)
    missing = [str(path) for path in result if not path.exists()]
    if missing:
        raise FileNotFoundError(f"{label} missing artifacts: {', '.join(missing)}")
    return result


def discover(ctx: StageContext) -> List[Path]:
    return _require([ctx.config.session_workdir / "run_manifest.json"], "discover")


def generate_config(ctx: StageContext) -> List[Path]:
    if ctx.config.source is None:
        raise ConfigError("run requires a pipeline config loaded from a file")
    _require([ctx.config.source], "generate_config")
    marker = Path(ctx.outputs["qc_dir"]) / "config_available.json"
    return [_write_json(marker, {"valid": True, "config": str(ctx.config.source)})]


def validate_config(ctx: StageContext) -> List[Path]:
    ctx.config.validate_schema()
    ctx.config.assert_runnable(ctx.target_stage)
    path = Path(ctx.outputs["qc_dir"]) / "config_validation.json"
    return [_write_json(path, {"valid": True, "unresolved_parameters": []})]


def _finalize_bids(ctx: StageContext, outputs: Iterable[Path]) -> List[Path]:
    report = finalize_bids_dataset(ctx.config)
    report_path = Path(ctx.outputs["qc_dir"]) / "bids_finalize.json"
    _write_json(report_path, report)
    artifacts = [
        *outputs,
        *(Path(path) for path in report["events_written"]),
        *(Path(path) for path in report["json_artifacts"]),
        Path(report["readme"]),
        Path(report["bidsignore"]),
        report_path,
    ]
    return sorted(set(artifacts), key=str)


def _converted_bids_issues(ctx: StageContext) -> List[str]:
    resolver = ctx.resolver
    requirements = []
    if _t1_selector(ctx)["strategy"] == "same_session_first_valid":
        requirements.append(("anat", "T1w", None, None))
    requirements.extend(
        ("func", "bold", ctx.config.data["selection"]["tasks"][0], run)
        for run in ctx.config.data["selection"]["runs"]
    )
    requirements.extend(
        ("fmap", suffix, None, None)
        for suffix in ("magnitude1", "magnitude2", "phasediff")
    )

    issues = []
    for datatype, suffix, task, run in requirements:
        matches = resolver.query(
            subject=ctx.subject,
            session=ctx.session,
            datatype=datatype,
            suffix=suffix,
            task=task,
            run=run,
        )
        label = f"run-{run} {suffix}" if run is not None else suffix
        if len(matches) != 1:
            issues.append(f"expected one {label}, found {len(matches)}")
            continue
        sidecar = _sidecar(matches[0])
        if not sidecar.is_file():
            issues.append(f"missing {label} JSON sidecar: {sidecar}")
    return issues


def convert_bids(ctx: StageContext) -> List[Path]:
    conversion = ctx.config.data["conversion"]
    bids_dir = Path(ctx.outputs["bids_dir"])
    subject_dir = bids_dir / f"sub-{ctx.subject_label}" / f"ses-{ctx.session_label}"
    existing = list(subject_dir.rglob("*.nii.gz")) if subject_dir.exists() else []
    if not _converted_bids_issues(ctx) and not ctx.overwrite:
        return _finalize_bids(ctx, existing)
    command = [
        conversion["command"],
        "-d",
        ctx.config.data["dataset"]["root"],
        "-p",
        ctx.subject_label,
        "-s",
        ctx.session_label,
        "-c",
        conversion["dcm2bids_config"],
        "-o",
        str(bids_dir),
    ]
    if ctx.overwrite:
        command.extend(["--force_dcm2bids", "--clobber"])
    ctx.runner.run(command)
    outputs = sorted(subject_dir.rglob("*.nii.gz"))
    issues = _converted_bids_issues(ctx)
    if issues:
        raise RuntimeError(
            "dcm2bids completed without all required BIDS artifacts:\n- "
            + "\n- ".join(issues)
        )
    return _finalize_bids(ctx, outputs)


def bids_validate(ctx: StageContext) -> List[Path]:
    resolver = ctx.resolver
    issues: List[str] = []
    t1 = resolver.query(
        subject=ctx.subject, session=ctx.session, datatype="anat", suffix="T1w",
    )
    shared_t1 = _t1_selector(ctx)["strategy"] == "shared_session_preprocessed"
    if not shared_t1 and len(t1) != 1:
        issues.append(f"expected one T1w, found {len(t1)}")
    if shared_t1 and len(t1) > 1:
        issues.append(f"expected at most one unused session T1w, found {len(t1)}")
    for run in ctx.config.data["selection"]["runs"]:
        bold = resolver.query(
            subject=ctx.subject,
            session=ctx.session,
            datatype="func",
            suffix="bold",
            task=ctx.config.data["selection"]["tasks"][0],
            run=run,
        )
        if len(bold) != 1:
            issues.append(f"run-{run}: expected one BOLD file, found {len(bold)}")
        elif not _sidecar(bold[0]).exists():
            issues.append(f"run-{run}: missing BOLD JSON sidecar")
    for suffix in ("magnitude1", "magnitude2", "phasediff"):
        matches = resolver.query(
            subject=ctx.subject, session=ctx.session, datatype="fmap", suffix=suffix,
        )
        if len(matches) != 1:
            issues.append(f"expected one {suffix}, found {len(matches)}")
    report_path = Path(ctx.outputs["qc_dir"]) / "bids_validation.json"
    if issues:
        _write_json(
            report_path, {"validator": "internal", "valid": False, "issues": issues},
        )
        raise ValueError("BIDS validation failed: " + "; ".join(issues))

    bids_dir = Path(ctx.outputs["bids_dir"])
    validator = shutil.which("bids-validator")
    installed_version = ""
    if validator:
        version_result = ctx.runner.run([validator, "--version"], check=False)
        installed_version = (version_result.stdout or version_result.stderr).strip()
    if validator and "1.15.0" in installed_version:
        command = [validator, str(bids_dir), "--json"]
        validator_name = "bids-validator@1.15.0"
    else:
        npx = shutil.which("npx")
        if not npx:
            detail = (
                f"; installed version was {installed_version!r}" if validator else ""
            )
            raise ConfigError(
                "BIDS Validator 1.15.0 is unavailable (matching binary or npx required)"
                + detail
            )
        command = [npx, "--yes", "bids-validator@1.15.0", str(bids_dir), "--json"]
        validator_name = "bids-validator@1.15.0"
    result = ctx.runner.run(command, check=False)
    try:
        payload = json.loads(result.stdout)
    except json.JSONDecodeError as error:
        raise ValueError("official BIDS Validator did not return JSON") from error
    errors = payload.get("issues", {}).get("errors", [])
    warnings = payload.get("issues", {}).get("warnings", [])
    report = {
        "validator": validator_name,
        "valid": result.returncode == 0 and not errors,
        "returncode": result.returncode,
        "errors": errors,
        "warnings": warnings,
        "summary": payload.get("summary", {}),
        "internal_issues": [],
    }
    _write_json(report_path, report)
    if not report["valid"]:
        raise ValueError(f"official BIDS validation failed with {len(errors)} errors")
    return [report_path]


def dicom_bids_audit(ctx: StageContext) -> List[Path]:
    manifest_path = ctx.config.session_workdir / "run_manifest.json"
    with manifest_path.open("r", encoding="utf-8") as handle:
        manifest = json.load(handle)
    series = manifest.get("series", [])
    run_mapping = manifest.get("run_mapping", [])
    bold_series = [item for item in series if item.get("kind") == "bold"]
    by_series = {item["series_number"]: item for item in bold_series}
    rows = []
    issues: List[str] = []
    metadata_signatures = []
    mapped_runs = [item.get("run") for item in run_mapping]
    mapped_series = [item.get("series_number") for item in run_mapping]
    manifest_selected_runs = [
        item.get("run") for item in run_mapping if item.get("selected") is True
    ]
    configured_runs = ctx.config.data["selection"]["runs"]
    if manifest_selected_runs != configured_runs:
        issues.append(
            f"run_manifest selected runs {manifest_selected_runs} do not match "
            f"configuration {configured_runs}"
        )
    bold_series_numbers = [item.get("series_number") for item in bold_series]
    if len(set(mapped_runs)) != len(mapped_runs):
        issues.append("run_manifest has duplicate run labels")
    if len(set(mapped_series)) != len(mapped_series):
        issues.append("run_manifest maps multiple runs to one DICOM series")
    if len(set(bold_series_numbers)) != len(bold_series_numbers):
        issues.append("run_manifest has duplicate BOLD series numbers")
    if len(run_mapping) != len(bold_series):
        issues.append(
            f"run_manifest maps {len(run_mapping)} runs but discovered "
            f"{len(bold_series)} BOLD series"
        )
    for mapping in run_mapping:
        run = mapping.get("run")
        series_number = mapping.get("series_number")
        source = by_series.get(series_number)
        if source is None:
            issues.append(
                f"run-{run}: BOLD series {series_number} missing from manifest"
            )
            continue
        try:
            bold = ctx.resolver.one(
                subject=ctx.subject,
                session=ctx.session,
                datatype="func",
                suffix="bold",
                task=ctx.config.data["selection"]["tasks"][0],
                run=run,
            )
        except FileNotFoundError as error:
            issues.append(f"run-{run}: {error}")
            continue
        try:
            image_shape = nib.load(str(bold)).shape
            volumes = int(image_shape[3]) if len(image_shape) == 4 else None
            metadata = json.loads(_sidecar(bold).read_text(encoding="utf-8"))
        except (FileNotFoundError, OSError, ValueError) as error:
            issues.append(f"run-{run}: unreadable BIDS image or sidecar: {error}")
            continue
        source_count = source.get("file_count")
        checks = {
            "volume_count": source_count is not None and source_count == volumes,
            "series_number": metadata.get("SeriesNumber") == series_number,
            "series_description": metadata.get("SeriesDescription")
            == source.get("description"),
            "protocol": metadata.get("ProtocolName") == source.get("protocol"),
            "repetition_time": metadata.get("RepetitionTime")
            == source.get("repetition_time"),
            "effective_echo_spacing": metadata.get("EffectiveEchoSpacing")
            == source.get("effective_echo_spacing"),
            "phase_encoding_direction": metadata.get("PhaseEncodingDirection")
            == source.get("phase_encoding_direction"),
            "slice_timing_count": len(metadata.get("SliceTiming", []))
            == source.get("slice_timing_count"),
        }
        failed = [name for name, passed in checks.items() if not passed]
        if failed:
            issues.append(f"run-{run}: failed checks: {', '.join(failed)}")
        metadata_signatures.append(
            (
                run,
                metadata.get("RepetitionTime"),
                len(metadata.get("SliceTiming", [])),
                metadata.get("EffectiveEchoSpacing"),
                metadata.get("PhaseEncodingDirection"),
            )
        )
        rows.append(
            {
                "run": run,
                "series_number": series_number,
                "series_description": source.get("description"),
                "dicom_files": source_count,
                "nifti_volumes": volumes,
                "checks": checks,
                "matches": all(checks.values()),
            }
        )
    if metadata_signatures:
        baseline = metadata_signatures[0][1:]
        inconsistent = [
            run for run, *values in metadata_signatures[1:] if tuple(values) != baseline
        ]
        if inconsistent:
            issues.append(
                "inconsistent BOLD TR/SliceTiming count/EffectiveEchoSpacing/"
                f"PhaseEncodingDirection in runs: {', '.join(inconsistent)}"
            )
    valid = bool(rows) and not issues and len(rows) == len(run_mapping)
    path = Path(ctx.outputs["qc_dir"]) / "dicom_bids_audit.json"
    _write_json(path, {"valid": valid, "issues": issues, "runs": rows})
    if not valid:
        raise ValueError("DICOM/BIDS ordering audit failed: " + "; ".join(issues))
    return [path]


def shared_anatomy_output_paths(ctx: StageContext) -> List[Path]:
    output = _anatomy_preproc_dir(ctx)
    return [
        output / "T1_brain.nii.gz",
        output / "T1_brain_mixeltype.nii.gz",
        output / "T1_brain_pve_0.nii.gz",
        output / "T1_brain_pve_1.nii.gz",
        output / "T1_brain_pve_2.nii.gz",
        output / "T1_brain_pveseg.nii.gz",
        output / "T1_brain_restore.nii.gz",
        output / "T1_brain_seg.nii.gz",
        output / "T1_wmseg.nii.gz",
        output / "T1_gm_mask.nii.gz",
    ]


def session_fieldmap_output_paths(ctx: StageContext) -> List[Path]:
    output = _session_fieldmap_dir(ctx)
    return [
        output / "fmap_mag_brain1.nii.gz",
        output / "fmap_mag_brain.nii.gz",
        output / "fmap_rads.nii.gz",
    ]


def prepare_shared_anatomy(ctx: StageContext) -> List[Path]:
    """Prepare or validate the subject-level anatomy exactly once."""
    t1 = _processing_t1(ctx)
    outputs = shared_anatomy_output_paths(ctx)
    shared = _t1_selector(ctx)["strategy"] == "shared_session_preprocessed"
    if shared:
        _require([t1, *outputs], "shared anatomy")
        return outputs
    if all(path.exists() for path in outputs) and not ctx.overwrite:
        return outputs

    output = _anatomy_preproc_dir(ctx)
    output.mkdir(parents=True, exist_ok=True)
    anat_brain = outputs[0]
    fast_prefix = output / "T1_brain"
    wmseg = outputs[-2]
    gmseg = outputs[-1]
    anatomical = ctx.config.data["anatomical"]
    ctx.runner.run(
        [
            "bet2",
            str(t1),
            str(anat_brain),
            "-f",
            str(anatomical["bet_fraction"]),
        ]
    )
    ctx.runner.run(
        [
            "fast",
            "-B",
            "-I",
            "10",
            "-l",
            "10",
            "-o",
            str(fast_prefix),
            str(anat_brain),
        ]
    )
    ctx.runner.run(
        [
            "fslmaths",
            str(output / "T1_brain_pve_2.nii.gz"),
            "-thr",
            str(anatomical["wm_threshold"]),
            "-bin",
            str(wmseg),
        ]
    )
    ctx.runner.run(
        [
            "fslmaths",
            str(output / "T1_brain_pve_1.nii.gz"),
            "-thr",
            str(anatomical["gm_threshold"]),
            "-bin",
            str(gmseg),
        ]
    )
    return _require(outputs, "shared anatomy")


def prepare_session_fieldmap(ctx: StageContext) -> List[Path]:
    """Prepare the field map owned by one session."""
    _require(shared_anatomy_output_paths(ctx), "shared anatomy")
    resolver = ctx.resolver
    magnitude = resolver.one(
        subject=ctx.subject,
        session=ctx.session,
        datatype="fmap",
        suffix="magnitude1",
    )
    phasediff = resolver.one(
        subject=ctx.subject,
        session=ctx.session,
        datatype="fmap",
        suffix="phasediff",
    )
    output = _session_fieldmap_dir(ctx)
    output.mkdir(parents=True, exist_ok=True)
    outputs = session_fieldmap_output_paths(ctx)
    if all(path.exists() for path in outputs) and not ctx.overwrite:
        return outputs

    fmap_brain1, fmap_brain, fmap_rads = outputs
    anatomical = ctx.config.data["anatomical"]
    ctx.runner.run(
        [
            "bet2",
            str(magnitude),
            str(fmap_brain1),
            "-f",
            str(anatomical["bet_fraction"]),
        ]
    )
    ctx.runner.run(["fslmaths", str(fmap_brain1), "-ero", str(fmap_brain)])
    delta_te = ctx.config.data["preprocessing"]["fieldmap_delta_te_ms"]
    ctx.runner.run(
        [
            "fsl_prepare_fieldmap",
            "SIEMENS",
            str(phasediff),
            str(fmap_brain),
            str(fmap_rads),
            str(delta_te),
        ]
    )
    return _require(outputs, "session fieldmap")


def anat_fieldmap(ctx: StageContext) -> List[Path]:
    """Backward-compatible wrapper for anatomy and session field-map setup."""
    anatomy = prepare_shared_anatomy(ctx)
    fieldmap = prepare_session_fieldmap(ctx)
    return [*anatomy, *fieldmap]



def freesurfer_prepare(ctx: StageContext) -> List[Path]:
    config = ctx.config.data["freesurfer"]
    recon_name = config["subject_mapping"].get(ctx.subject)
    if not recon_name:
        raise ConfigError(f"no FreeSurfer mapping for {ctx.subject}")
    subject_dir = Path(config["subjects_dir"]) / recon_name
    t1 = _processing_t1(ctx)
    if config["mode"] == "recon_all":
        ctx.runner.run(["recon-all", "-s", recon_name, "-i", str(t1), "-all"])
    elif config["mode"] == "disabled":
        raise ConfigError("FreeSurfer is disabled but surface processing is requested")
    required = [
        subject_dir / "mri" / "brainmask.mgz",
        subject_dir / "surf" / "lh.white",
        subject_dir / "surf" / "rh.white",
    ]
    _require(required, "freesurfer_prepare")
    marker = Path(ctx.outputs["qc_dir"]) / "freesurfer_prepare.json"
    _write_json(
        marker,
        {
            "mode": config["mode"],
            "subject": recon_name,
            "subjects_dir": config["subjects_dir"],
            "valid": True,
        },
    )
    return [marker, *required]


def _selected_bold(ctx: StageContext) -> List[Path]:
    task = ctx.config.data["selection"]["tasks"][0]
    return [
        ctx.resolver.one(
            subject=ctx.subject,
            session=ctx.session,
            datatype="func",
            suffix="bold",
            task=task,
            run=run,
        )
        for run in ctx.config.data["selection"]["runs"]
    ]


def registration_output_paths(ctx: StageContext) -> List[Path]:
    """Return the subject-level registration artifacts in stable order."""
    reg_dir = Path(ctx.outputs["preproc_dir"]) / ctx.subject / "reg_output"
    return [
        reg_dir / "register.dof6.dat",
        reg_dir / "init.register.dof6.dat",
        reg_dir / "register.dof6.dat.mincost",
        reg_dir / "register.dof6.dat.param",
        reg_dir / "register.downsampledfunc.dof6.dat",
        reg_dir / "init.register.downsampledfunc.dof6.dat",
        reg_dir / "register.downsampledfunc.dof6.dat.mincost",
        reg_dir / "register.downsampledfunc.dof6.dat.param",
    ]


def native_registration_output_paths(ctx: StageContext) -> List[Path]:
    """Return registration outputs driven by the native one-volume image."""
    return registration_output_paths(ctx)[:4]


def downsampled_registration_output_paths(
    ctx: StageContext,
) -> List[Path]:
    """Return registration outputs driven by the downsampled 4D image."""
    return registration_output_paths(ctx)[4:]


def preprocess_run_output_paths(ctx: StageContext, run: str) -> List[Path]:
    """Return task-owned preprocessing outputs for one acquired run."""
    run_dir = (
        Path(ctx.outputs["preproc_dir"])
        / ctx.subject
        / ctx.session
        / f"run-{run}"
    )
    return [
        run_dir / "f_skip_stc_mc.nii.gz.par",
        run_dir / "f_skip_stc_mc.nii.gz_mean_reg.nii.gz",
        run_dir / "f_skip_stc_mc_fm_warp.nii.gz",
        run_dir / "f_skip_stc_mc_fm.nii.gz",
        run_dir / "f_skip_stc_mc_fm_1vol.nii.gz",
        run_dir / "f_downsampled.nii.gz",
    ]


def preprocess_run_epi_output_paths(
    ctx: StageContext, run: str
) -> List[Path]:
    """Return the durable outputs needed after slicetimer/MCFLIRT/epi_reg."""
    run_dir = (
        Path(ctx.outputs["preproc_dir"])
        / ctx.subject
        / ctx.session
        / f"run-{run}"
    )
    complete = preprocess_run_output_paths(ctx, run)
    return [
        run_dir / "slice_timing_fraction.txt",
        run_dir / "f_skip_stc_mc.nii.gz",
        complete[0],
        complete[1],
        complete[2],
        complete[4],
    ]


def preprocess_run_applywarp_output_paths(
    ctx: StageContext, run: str
) -> List[Path]:
    """Return the complete 4D applywarp output for one run."""
    return [preprocess_run_output_paths(ctx, run)[3]]


def preprocess_run_downsample_output_paths(
    ctx: StageContext, run: str
) -> List[Path]:
    """Return the final downsampled 4D output for one run."""
    return [preprocess_run_output_paths(ctx, run)[5]]


def _preprocess_runner_for_run(ctx: StageContext, run: str) -> CommandRunner:
    if not isinstance(ctx.runner, CommandRunner):
        return ctx.runner
    log_path = (
        Path(ctx.outputs["logs_dir"])
        / "preprocess_func"
        / ctx.subject
        / ctx.session
        / f"run-{run}.commands.jsonl"
    )
    if hasattr(ctx.runner, "child"):
        return ctx.runner.child(log_path)
    return CommandRunner(log_path, env=ctx.runner.env)


def validate_image_output(path: Path) -> Dict[str, object]:
    try:
        # A persistent opener lets sequential volume reads advance through a
        # .nii.gz stream instead of reopening and decompressing it per volume.
        image = nib.load(str(path), keep_file_open=True)
    except Exception as error:
        raise ValueError(f"cannot load image output {path}: {error}") from error
    shape = tuple(int(value) for value in image.shape)
    if not shape or any(value <= 0 for value in shape):
        raise ValueError(f"image output has invalid shape {shape}: {path}")
    affine = np.asarray(image.affine)
    if affine.shape != (4, 4) or not np.isfinite(affine).all():
        raise ValueError(f"image output has an invalid affine: {path}")

    data = image.dataobj
    if len(shape) >= 4:
        for volume in range(shape[-1]):
            if not np.isfinite(np.asanyarray(data[..., volume])).all():
                raise ValueError(f"image output contains non-finite values: {path}")
    elif not np.isfinite(np.asanyarray(data)).all():
        raise ValueError(f"image output contains non-finite values: {path}")
    return {
        "path": str(path),
        "shape": list(shape),
        "dtype": str(image.get_data_dtype()),
        "affine": affine.tolist(),
        "finite": True,
    }


def validate_preprocess_run_outputs(
    ctx: StageContext,
    run: str,
    bold: Optional[Path] = None,
) -> Dict[str, object]:
    """Semantically validate the complete output set for one run."""
    if bold is None:
        selected = dict(
            zip(ctx.config.data["selection"]["runs"], _selected_bold(ctx))
        )
        if run not in selected:
            raise ValueError(f"run-{run} is not selected for {ctx.session}")
        bold = selected[run]
    bold = Path(bold)
    outputs = preprocess_run_output_paths(ctx, run)
    _require(outputs, f"run-{run} preprocess_func")
    sidecar = _sidecar(bold)
    with sidecar.open("r", encoding="utf-8") as handle:
        metadata = json.load(handle)
    timing = metadata.get("SliceTiming")
    if not isinstance(timing, list) or not timing:
        raise ValueError(f"SliceTiming is absent from {sidecar}")

    bold_info = validate_image_output(bold)
    bold_shape = tuple(bold_info["shape"])
    if len(bold_shape) != 4:
        raise ValueError(f"BOLD input must be four-dimensional: {bold}")
    motion = outputs[0]
    if motion.stat().st_size <= 0:
        raise ValueError(f"motion parameter output is empty: {motion}")

    images = [validate_image_output(path) for path in outputs[1:]]
    warped_shape = tuple(images[2]["shape"])
    downsampled_shape = tuple(images[4]["shape"])
    for label, shape in (
        ("warped", warped_shape),
        ("downsampled", downsampled_shape),
    ):
        if len(shape) != 4 or shape[-1] != bold_shape[-1]:
            raise ValueError(
                f"run-{run} {label} volume count {shape} "
                f"does not match BOLD {bold_shape}"
            )
    one_volume_shape = tuple(images[3]["shape"])
    if len(one_volume_shape) == 4 and one_volume_shape[-1] != 1:
        raise ValueError(
            f"run-{run} one-volume output has invalid shape {one_volume_shape}"
        )
    if len(one_volume_shape) not in (3, 4):
        raise ValueError(
            f"run-{run} one-volume output has invalid shape {one_volume_shape}"
        )

    timing_path = outputs[-1].parent / "slice_timing_fraction.txt"
    values = [
        float(line)
        for line in timing_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    if len(values) != len(timing) or not np.isfinite(values).all():
        raise ValueError(f"run-{run} slice timing output is invalid: {timing_path}")
    return {
        "valid": True,
        "run": run,
        "bold": bold_info,
        "sidecar": str(sidecar),
        "slice_timing_entries": len(values),
        "outputs": images,
        "motion_parameters": str(motion),
    }


PREPROCESS_RUN_PHASES = frozenset(
    {"complete", "epi_ready", "applywarp", "downsample"}
)


def validate_preprocess_run_phase_outputs(
    ctx: StageContext,
    run: str,
    bold: Path,
    phase: str,
) -> Dict[str, object]:
    """Semantically validate one durable preprocessing phase."""
    if phase not in PREPROCESS_RUN_PHASES:
        raise ValueError(f"unsupported preprocessing phase: {phase}")
    if phase == "complete":
        return validate_preprocess_run_outputs(ctx, run, bold)

    bold = Path(bold)
    if phase == "epi_ready":
        outputs = preprocess_run_epi_output_paths(ctx, run)
    elif phase == "applywarp":
        outputs = preprocess_run_applywarp_output_paths(ctx, run)
    else:
        outputs = preprocess_run_downsample_output_paths(ctx, run)
    _require(outputs, f"run-{run} {phase}")

    bold_info = validate_image_output(bold)
    bold_shape = tuple(bold_info["shape"])
    if len(bold_shape) != 4:
        raise ValueError(f"BOLD input must be four-dimensional: {bold}")

    if phase == "epi_ready":
        timing_path, mc, motion, mean, warp, one_volume = outputs
        sidecar = _sidecar(bold)
        with sidecar.open("r", encoding="utf-8") as handle:
            metadata = json.load(handle)
        timings = metadata.get("SliceTiming")
        if not isinstance(timings, list) or not timings:
            raise ValueError(f"SliceTiming is absent from {sidecar}")
        timing_values = [
            float(line)
            for line in timing_path.read_text(encoding="utf-8").splitlines()
            if line.strip()
        ]
        if (
            len(timing_values) != len(timings)
            or not np.isfinite(timing_values).all()
        ):
            raise ValueError(
                f"run-{run} slice timing output is invalid: {timing_path}"
            )
        try:
            motion_values = np.loadtxt(motion, ndmin=2)
        except Exception as error:
            raise ValueError(
                f"cannot load motion parameters: {motion}"
            ) from error
        if (
            motion_values.shape[0] != bold_shape[-1]
            or motion_values.shape[1] < 6
            or not np.isfinite(motion_values).all()
        ):
            raise ValueError(
                f"run-{run} motion parameters do not match BOLD: {motion}"
            )
        images = {
            "motion_corrected": validate_image_output(mc),
            "mean": validate_image_output(mean),
            "warp": validate_image_output(warp),
            "one_volume": validate_image_output(one_volume),
        }
        mc_shape = tuple(images["motion_corrected"]["shape"])
        if len(mc_shape) != 4 or mc_shape[-1] != bold_shape[-1]:
            raise ValueError(
                f"run-{run} motion-corrected data do not match BOLD"
            )
        for label in ("mean", "one_volume"):
            shape = tuple(images[label]["shape"])
            if len(shape) not in (3, 4) or (
                len(shape) == 4 and shape[-1] != 1
            ):
                raise ValueError(
                    f"run-{run} {label} output has invalid shape {shape}"
                )
        return {
            "valid": True,
            "phase": phase,
            "run": run,
            "bold": bold_info,
            "outputs": images,
            "motion_parameters": str(motion),
            "slice_timing_entries": len(timing_values),
        }

    image = validate_image_output(outputs[0])
    shape = tuple(image["shape"])
    if len(shape) != 4 or shape[-1] != bold_shape[-1]:
        raise ValueError(
            f"run-{run} {phase} volume count {shape} does not match "
            f"BOLD {bold_shape}"
        )
    return {
        "valid": True,
        "phase": phase,
        "run": run,
        "bold": bold_info,
        "outputs": [image],
    }


def preprocess_run(
    ctx: StageContext,
    run: str,
    bold: Optional[Path] = None,
    *,
    runner: Optional[CommandRunner] = None,
    validate_outputs: bool = False,
    phase: str = "complete",
) -> Dict[str, object]:
    """Preprocess one functional run without creating shared registration."""
    started = time.monotonic()
    if phase not in PREPROCESS_RUN_PHASES:
        raise ValueError(f"unsupported preprocessing phase: {phase}")
    if bold is None:
        selected = dict(
            zip(ctx.config.data["selection"]["runs"], _selected_bold(ctx))
        )
        if run not in selected:
            raise ValueError(f"run-{run} is not selected for {ctx.session}")
        bold = selected[run]
    bold = Path(bold)
    command_runner = runner or _preprocess_runner_for_run(ctx, run)

    anat_dir = _anatomy_preproc_dir(ctx)
    fieldmap_dir = _session_fieldmap_dir(ctx)
    t1 = _processing_t1(ctx)
    anatomical_brain = anat_dir / "T1_brain.nii.gz"
    wmseg = anat_dir / "T1_wmseg.nii.gz"
    fmap_brain = fieldmap_dir / "fmap_mag_brain.nii.gz"
    fmap_rads = fieldmap_dir / "fmap_rads.nii.gz"
    magnitude = ctx.resolver.one(
        subject=ctx.subject,
        session=ctx.session,
        datatype="fmap",
        suffix="magnitude1",
    )
    _require(
        [anatomical_brain, wmseg, fmap_brain, fmap_rads],
        "preprocess_func inputs",
    )

    run_dir = (
        Path(ctx.outputs["preproc_dir"])
        / ctx.subject
        / ctx.session
        / f"run-{run}"
    )
    run_dir.mkdir(parents=True, exist_ok=True)
    downsampled = run_dir / "f_downsampled.nii.gz"
    sidecar = _sidecar(bold)
    with sidecar.open("r", encoding="utf-8") as handle:
        metadata = json.load(handle)
    tr = float(metadata["RepetitionTime"])
    timings = metadata.get("SliceTiming")
    if not timings:
        raise ValueError(f"SliceTiming is absent from {sidecar}")
    timing_path = run_dir / "slice_timing_fraction.txt"
    slice_timing = ctx.config.data["preprocessing"]["slice_timing"]
    if phase in {"complete", "epi_ready"}:
        if slice_timing["mode"] == "from_bids":
            timing_content = (
                "\n".join(
                    f"{float(value) / tr:.18e}" for value in timings
                )
                + "\n"
            )
            atomic_write_text_if_changed(timing_path, timing_content)
        else:
            source = Path(slice_timing["path"]).expanduser().resolve()
            source_content = source.read_text(encoding="utf-8")
            try:
                fractions = [
                    float(line.strip())
                    for line in source_content.splitlines()
                    if line.strip()
                ]
            except ValueError as error:
                raise ValueError(
                    f"fixed slice timing contains a non-numeric value: {source}"
                ) from error
            if len(fractions) != len(timings):
                raise ValueError(
                    f"fixed slice timing has {len(fractions)} entries but "
                    f"BIDS metadata has {len(timings)} slices: {source}"
                )
            if not np.isfinite(fractions).all() or any(
                value < 0 or value >= 1 for value in fractions
            ):
                raise ValueError(
                    "fixed slice timing fractions must be finite in [0, 1): "
                    f"{source}"
                )
            if source != timing_path.resolve():
                atomic_write_text_if_changed(timing_path, source_content)

    stc = run_dir / "f_skip_stc.nii.gz"
    mc = run_dir / "f_skip_stc_mc.nii.gz"
    mean = run_dir / "f_skip_stc_mc.nii.gz_mean_reg.nii.gz"
    warped = run_dir / "f_skip_stc_mc_fm.nii.gz"
    warp = run_dir / "f_skip_stc_mc_fm_warp.nii.gz"
    one_volume = run_dir / "f_skip_stc_mc_fm_1vol.nii.gz"
    run_outputs = preprocess_run_output_paths(ctx, run)
    phase_outputs = {
        "complete": run_outputs,
        "epi_ready": preprocess_run_epi_output_paths(ctx, run),
        "applywarp": preprocess_run_applywarp_output_paths(ctx, run),
        "downsample": preprocess_run_downsample_output_paths(ctx, run),
    }.get(phase)
    recovered = (
        all(path.exists() for path in phase_outputs) and not ctx.overwrite
    )
    validation = None
    if recovered:
        try:
            validation = validate_preprocess_run_phase_outputs(
                ctx, run, bold, phase
            )
        except Exception:
            recovered = False
            validation = None
    if not recovered and phase in {"complete", "epi_ready"}:
        command_runner.run(
            [
                "slicetimer",
                "-i",
                str(bold),
                "-o",
                str(stc),
                "-r",
                str(tr),
                f"--tcustom={timing_path}",
            ]
        )
        command_runner.run(
            [
                "mcflirt",
                "-in",
                str(stc),
                "-out",
                str(mc),
                "-cost",
                "normmi",
                "-meanvol",
                "-plots",
            ]
        )
        echo_spacing = float(metadata["EffectiveEchoSpacing"])
        phase_encoding = metadata.get("PhaseEncodingDirection")
        if phase_encoding == "j-":
            pedir = "-y"
        elif phase_encoding == "j":
            pedir = "y"
        else:
            pedir = None
        if pedir is None:
            raise ValueError(
                "unsupported phase encoding direction for epi_reg: "
                f"{phase_encoding}"
            )
        epi_prefix = run_dir / "f_skip_stc_mc_fm"
        command_runner.run(
            [
                "epi_reg",
                f"--echospacing={echo_spacing}",
                f"--wmseg={wmseg}",
                f"--fmap={fmap_rads}",
                f"--fmapmag={magnitude}",
                f"--fmapmagbrain={fmap_brain}",
                f"--pedir={pedir}",
                f"--epi={mean}",
                f"--t1={t1}",
                f"--t1brain={anatomical_brain}",
                f"--out={epi_prefix}",
            ]
        )
        _require([warp, one_volume], f"run-{run} epi_reg")

    if not recovered and phase in {"complete", "applywarp"}:
        _require([mc, warp], f"run-{run} applywarp inputs")
        command_runner.run(
            [
                "applywarp",
                "-i",
                str(mc),
                "-r",
                str(t1),
                "-w",
                str(warp),
                "--interp=spline",
                "-o",
                str(warped),
            ]
        )

    if not recovered and phase in {"complete", "downsample"}:
        _require([warped], f"run-{run} downsample input")
        voxel_size = [
            str(item)
            for item in ctx.config.data["preprocessing"]["output_voxel_size"]
        ]
        command_runner.run(
            [
                "mri_convert",
                "--voxsize",
                *voxel_size,
                str(warped),
                str(downsampled),
            ]
        )

    _require(phase_outputs, f"run-{run} preprocess_func {phase}")
    if validate_outputs and validation is None:
        validation = validate_preprocess_run_phase_outputs(
            ctx, run, bold, phase
        )
    elif not validate_outputs:
        validation = None
    command_log = getattr(command_runner, "log_path", None)
    return {
        "run": run,
        "phase": phase,
        "outputs": phase_outputs,
        "recovered_existing_output": recovered,
        "duration_seconds": time.monotonic() - started,
        "command_log": str(command_log) if command_log is not None else None,
        "validation": validation,
    }


def prepare_shared_registration(
    ctx: StageContext,
    *,
    runner: Optional[CommandRunner] = None,
    phase: str = "complete",
) -> List[Path]:
    """Create the subject registration from the designated ses-01/run-01."""
    if ctx.session != PROTOCOL_REGISTRATION_SESSION:
        raise ValueError(
            "shared registration must be prepared from ses-01/run-01, not "
            f"{ctx.session}/{PROTOCOL_REGISTRATION_RUN}"
        )
    if phase not in {"complete", "native", "downsampled"}:
        raise ValueError(f"unsupported shared registration phase: {phase}")
    run = PROTOCOL_REGISTRATION_RUN
    run_outputs = preprocess_run_output_paths(ctx, run)
    one_volume = run_outputs[-2]
    downsampled = run_outputs[-1]
    outputs = registration_output_paths(ctx)
    if phase == "complete":
        selected_outputs = outputs
    elif phase == "native":
        selected_outputs = native_registration_output_paths(ctx)
    else:
        selected_outputs = downsampled_registration_output_paths(ctx)
    required_inputs = []
    if phase in {"complete", "native"}:
        required_inputs.append(one_volume)
    if phase in {"complete", "downsampled"}:
        required_inputs.append(downsampled)
    _require(required_inputs, f"ses-01/run-01 {phase} registration inputs")
    outputs[0].parent.mkdir(parents=True, exist_ok=True)
    register, init_register = outputs[:2]
    register_downsampled = outputs[4]
    init_register_downsampled = outputs[5]
    command_runner = runner or _preprocess_runner_for_run(ctx, run)
    recon_name = ctx.config.data["freesurfer"]["subject_mapping"][ctx.subject]
    if phase in {"complete", "native"} and (
        not register.exists() or not init_register.exists() or ctx.overwrite
    ):
        command_runner.run(
            [
                "bbregister",
                "--s",
                recon_name,
                "--init-fsl",
                "--6",
                "--bold",
                "--mov",
                str(one_volume),
                "--reg",
                str(register),
                "--init-reg-out",
                str(init_register),
                "--frame",
                "0",
            ]
        )
    if phase in {"complete", "downsampled"} and (
        not register_downsampled.exists()
        or not init_register_downsampled.exists()
        or ctx.overwrite
    ):
        command_runner.run(
            [
                "bbregister",
                "--s",
                recon_name,
                "--init-fsl",
                "--6",
                "--bold",
                "--mov",
                str(downsampled),
                "--reg",
                str(register_downsampled),
                "--init-reg-out",
                str(init_register_downsampled),
                "--frame",
                "0",
            ]
        )
    return _require(selected_outputs, f"ses-01/run-01 {phase} registration")


def preprocess_func(ctx: StageContext) -> List[Path]:
    """Backward-compatible single-session preprocessing wrapper."""
    anat_dir = _anatomy_preproc_dir(ctx)
    fieldmap_dir = _session_fieldmap_dir(ctx)
    anatomical_brain = anat_dir / "T1_brain.nii.gz"
    wmseg = anat_dir / "T1_wmseg.nii.gz"
    fmap_brain = fieldmap_dir / "fmap_mag_brain.nii.gz"
    fmap_rads = fieldmap_dir / "fmap_rads.nii.gz"
    _require(
        [anatomical_brain, wmseg, fmap_brain, fmap_rads],
        "preprocess_func inputs",
    )

    registration_outputs = registration_output_paths(ctx)
    selected_runs = ctx.config.data["selection"]["runs"]
    registration_driver_selected = (
        ctx.session == PROTOCOL_REGISTRATION_SESSION
        and PROTOCOL_REGISTRATION_RUN in selected_runs
    )

    max_parallel_runs = int(
        ctx.config.data["preprocessing"]["max_parallel_runs"]
    )
    selected_bold = _selected_bold(ctx)
    run_inputs = list(zip(selected_runs, selected_bold))
    worker_count = min(max_parallel_runs, len(run_inputs))
    results_by_run: Dict[str, Dict[str, object]] = {}
    failures: Dict[str, str] = {}

    if worker_count == 1:
        for run, bold in run_inputs:
            runner = _preprocess_runner_for_run(ctx, run)
            results_by_run[run] = preprocess_run(
                ctx, run, bold, runner=runner
            )
            if (
                ctx.session == PROTOCOL_REGISTRATION_SESSION
                and run == PROTOCOL_REGISTRATION_RUN
            ):
                prepare_shared_registration(ctx, runner=runner)
    else:
        runners = {
            run: _preprocess_runner_for_run(ctx, run)
            for run, _ in run_inputs
        }
        with ThreadPoolExecutor(
            max_workers=worker_count,
            thread_name_prefix="fmri-preprocess",
        ) as executor:
            futures = {
                executor.submit(
                    preprocess_run,
                    ctx,
                    run,
                    bold,
                    runner=runners[run],
                ): run
                for run, bold in run_inputs
            }
            for future in as_completed(futures):
                run = futures[future]
                try:
                    results_by_run[run] = future.result()
                    if (
                        ctx.session == PROTOCOL_REGISTRATION_SESSION
                        and run == PROTOCOL_REGISTRATION_RUN
                    ):
                        prepare_shared_registration(ctx, runner=runners[run])
                except Exception as error:
                    failures[run] = f"{type(error).__name__}: {error}"

    report_path = Path(ctx.outputs["qc_dir"]) / "preprocess_func_execution.json"
    ordered_results = [
        results_by_run[run] for run in selected_runs if run in results_by_run
    ]
    report = {
        "valid": not failures and len(ordered_results) == len(selected_runs),
        "subject": ctx.subject,
        "session": ctx.session,
        "configured_max_parallel_runs": max_parallel_runs,
        "worker_count": worker_count,
        "registration_reused": (
            not registration_driver_selected
            and all(path.is_file() for path in registration_outputs)
        ),
        "registration_required_for_surface": True,
        "registration_outputs": [str(path) for path in registration_outputs],
        "runs": [
            {
                **result,
                "outputs": [str(path) for path in result["outputs"]],
            }
            for result in ordered_results
        ],
        "failures": failures,
    }
    _write_json(report_path, report)
    if failures:
        details = "; ".join(
            f"run-{run}: {message}" for run, message in sorted(failures.items())
        )
        raise RuntimeError(f"parallel functional preprocessing failed: {details}")
    if not report["valid"]:
        raise RuntimeError(
            "functional preprocessing did not return every selected run"
        )

    outputs = [
        path
        for run in selected_runs
        for path in results_by_run[run]["outputs"]
    ]
    required_registration = (
        registration_outputs if registration_driver_selected else []
    )
    return _require(
        [*outputs, *required_registration, report_path],
        "preprocess_func",
    )


def validate_design(ctx: StageContext) -> List[Path]:
    design = ctx.config.data["glm"]["design"]
    condition_ids = load_design_condition_ids(design["path"])
    event_paths = [Path(path) for path in write_events_files(ctx.config)]
    design_runs, summary = load_design_runs(
        design["path"], design["selected_run_indices"]
    )
    functional = [
        Path(ctx.outputs["preproc_dir"])
        / ctx.subject
        / ctx.session
        / f"run-{run}"
        / "f_downsampled.nii.gz"
        for run in ctx.config.data["selection"]["runs"]
    ]
    report = validate_design_alignment(
        design_runs,
        functional,
        int(ctx.config.data["glm"]["drop_last_trs"]),
        run_labels=ctx.config.data["selection"]["runs"],
        expected_events_per_run=ctx.config.data["beta_extraction"]["stimuli_per_run"],
    )
    path = Path(ctx.outputs["qc_dir"]) / "design_validation.json"
    validation = {
        "valid": True,
        "summary": summary.__dict__,
        "runs": report,
        "condition_ids": (
            {
                "provided": True,
                "count": int(condition_ids.size),
            }
            if condition_ids is not None
            else {"provided": False, "count": 0}
        ),
    }
    return [*event_paths, _write_json(path, validation)]


def _processing_mode(ctx: StageContext) -> str:
    return str(ctx.config.data["glm"]["mode"])


def _surface_functional_root(ctx: StageContext) -> Path:
    return (
        Path(ctx.outputs["surface_dir"])
        / "functional"
        / ctx.subject
        / ctx.session
    )


def _surface_functional_path(
    ctx: StageContext, run: str, hemi: str, *, kind: str = "fs5"
) -> Path:
    names = {
        "native": f"{hemi}.func.nativesurface.nii.gz",
        "fs5": f"{hemi}.func.fs5.nii.gz",
    }
    return _surface_functional_root(ctx) / f"run-{run}" / names[kind]


def project_func_surface(ctx: StageContext) -> List[Path]:
    """Project each preprocessed BOLD run before GLM, as in the historical flow."""
    report_path = Path(ctx.outputs["qc_dir"]) / "functional_surface_projection.json"
    if _processing_mode(ctx) == "volume_first":
        return [
            _write_json(
                report_path,
                {"valid": True, "skipped": True, "mode": "volume_first"},
            )
        ]

    runs = ctx.config.data["selection"]["runs"]
    hemispheres = ctx.config.data["glm"]["hemispheres"]
    projection = ctx.config.data["surface"]["functional_projection"]
    space = ctx.config.data["surface"]["space"]
    recon_name = ctx.config.data["freesurfer"]["subject_mapping"][ctx.subject]
    preproc_subject = Path(ctx.outputs["preproc_dir"]) / ctx.subject
    registration_dir = preproc_subject / "reg_output"
    register = registration_dir / "register.downsampledfunc.dof6.dat"
    native_register = registration_dir / "register.dof6.dat"
    first_run_dir = preproc_subject / ctx.session / f"run-{runs[0]}"
    one_volume = first_run_dir / "f_skip_stc_mc_fm_1vol.nii.gz"
    functional = [
        preproc_subject / ctx.session / f"run-{run}" / "f_downsampled.nii.gz"
        for run in runs
    ]
    _require(
        [register, native_register, one_volume, *functional],
        "project_func_surface inputs",
    )

    roi_output = _surface_functional_root(ctx) / "ROIs"
    roi_output.mkdir(parents=True, exist_ok=True)
    masks: List[Path] = []
    for hemi in hemispheres:
        mask = roi_output / f"brain_mask.self.{hemi}.nii.gz"
        if ctx.overwrite or not mask.exists():
            ctx.runner.run(
                [
                    "mri_vol2surf",
                    "--mov",
                    str(one_volume),
                    "--reg",
                    str(native_register),
                    "--trgsubject",
                    recon_name,
                    "--interp",
                    "nearest",
                    "--projfrac",
                    "0.5",
                    "--hemi",
                    hemi,
                    "--o",
                    str(mask),
                    "--noreshape",
                    "--cortex",
                ]
            )
            ctx.runner.run(
                ["mri_binarize", "--i", str(mask), "--min", "0.00001", "--o", str(mask)]
            )
        masks.append(mask)

    artifacts: List[Path] = []
    rows = []
    for run, volume in zip(runs, functional):
        run_dir = _surface_functional_root(ctx) / f"run-{run}"
        run_dir.mkdir(parents=True, exist_ok=True)
        native_paths = {
            hemi: _surface_functional_path(ctx, run, hemi, kind="native")
            for hemi in hemispheres
        }
        fs5_paths = {
            hemi: _surface_functional_path(ctx, run, hemi, kind="fs5")
            for hemi in hemispheres
        }
        for hemi in hemispheres:
            native = native_paths[hemi]
            if ctx.overwrite or not native.exists():
                ctx.runner.run(
                    [
                        "mri_vol2surf",
                        "--mov",
                        str(volume),
                        "--reg",
                        str(register),
                        "--trgsubject",
                        recon_name,
                        "--interp",
                        str(projection["interpolation"]),
                        "--projfrac",
                        str(projection["projection_fraction"]),
                        "--hemi",
                        hemi,
                        "--o",
                        str(native),
                        "--noreshape",
                        "--cortex",
                    ]
                )
        for hemi in hemispheres:
            standard = fs5_paths[hemi]
            if ctx.overwrite or not standard.exists():
                ctx.runner.run(
                    [
                        "mri_surf2surf",
                        "--sval",
                        str(native_paths[hemi]),
                        "--srcsubject",
                        recon_name,
                        "--trgsubject",
                        space,
                        "--hemi",
                        hemi,
                        "--tval",
                        str(standard),
                        "--cortex",
                    ]
                )
        for hemi in hemispheres:
            image = nib.load(str(fs5_paths[hemi]))
            expected_timepoints = nib.load(str(volume)).shape[-1]
            if len(image.shape) != 4 or image.shape[-1] != expected_timepoints:
                raise ValueError(
                    f"run-{run} {hemi}: projected shape {image.shape} does not "
                    f"preserve {expected_timepoints} timepoints"
                )
            rows.append(
                {
                    "run": run,
                    "hemisphere": hemi,
                    "volume": str(volume),
                    "native": str(native_paths[hemi]),
                    "fsaverage5": str(fs5_paths[hemi]),
                    "shape": list(image.shape),
                }
            )
            artifacts.extend([native_paths[hemi], fs5_paths[hemi]])

    _require([*masks, *artifacts], "project_func_surface")
    report = _write_json(
        report_path,
        {
            "valid": True,
            "mode": "surface_first",
            "space": space,
            "interpolation": projection["interpolation"],
            "projection_fraction": projection["projection_fraction"],
            "cortex_only": projection["cortex_only"],
            "smooth_before_glm": projection["smooth_before_glm"],
            "hemisphere_order": hemispheres,
            "brain_masks": [str(path) for path in masks],
            "runs": rows,
        },
    )
    return [*masks, *artifacts, report]


def _glm_functional_paths(ctx: StageContext) -> List[Path]:
    return [
        Path(ctx.outputs["preproc_dir"])
        / ctx.subject
        / ctx.session
        / f"run-{run}"
        / "f_downsampled.nii.gz"
        for run in ctx.config.data["selection"]["runs"]
    ]


def _validate_glm_inputs(
    ctx: StageContext,
    design_runs: Sequence[np.ndarray],
    functional: Sequence[Path],
) -> tuple[float, Path]:
    runs = ctx.config.data["selection"]["runs"]
    bold_paths = _selected_bold(ctx)
    issues: List[str] = []
    rows = []
    reference_shape = None
    reference_affine = None
    trs: List[float] = []
    estimated_bytes = 0
    drop = int(ctx.config.data["glm"]["drop_last_trs"])

    for run, design, functional_path, bold_path in zip(
        runs, design_runs, functional, bold_paths
    ):
        try:
            image = nib.load(str(functional_path))
        except (FileNotFoundError, OSError) as error:
            issues.append(f"run-{run}: unreadable functional image: {error}")
            continue
        if len(image.shape) != 4:
            issues.append(f"run-{run}: functional image is not 4D: {image.shape}")
            continue
        spatial_shape = tuple(int(value) for value in image.shape[:3])
        if reference_shape is None:
            reference_shape = spatial_shape
            reference_affine = image.affine
        else:
            if spatial_shape != reference_shape:
                issues.append(
                    f"run-{run}: spatial shape {spatial_shape} != {reference_shape}"
                )
            if not np.allclose(image.affine, reference_affine, rtol=1e-5, atol=1e-5):
                issues.append(f"run-{run}: affine differs from the first selected run")
        retained = int(image.shape[3]) - drop
        estimated_bytes += int(np.prod(spatial_shape)) * retained * np.dtype(
            np.float64
        ).itemsize
        try:
            metadata = json.loads(_sidecar(bold_path).read_text(encoding="utf-8"))
            tr = float(metadata["RepetitionTime"])
            if not np.isfinite(tr) or tr <= 0:
                raise ValueError(f"invalid RepetitionTime {tr!r}")
            trs.append(tr)
        except (KeyError, OSError, TypeError, ValueError, json.JSONDecodeError) as error:
            issues.append(f"run-{run}: invalid BOLD RepetitionTime: {error}")
            tr = None
        rows.append(
            {
                "run": run,
                "functional_path": str(functional_path),
                "bold_sidecar": str(_sidecar(bold_path)),
                "shape": list(image.shape),
                "dtype": str(image.get_data_dtype()),
                "retained_timepoints": retained,
                "design_shape": list(design.shape),
                "repetition_time": tr,
            }
        )

    if trs and any(not np.isclose(value, trs[0]) for value in trs[1:]):
        issues.append(f"selected runs have inconsistent RepetitionTime values: {trs}")
    if trs and not np.isclose(trs[0], LEGACY_GLM_TR_SECONDS):
        issues.append(
            f"RepetitionTime {trs[0]} does not match legacy GLM value "
            f"{LEGACY_GLM_TR_SECONDS}"
        )
    report = {
        "valid": not issues and len(rows) == len(runs),
        "subject": ctx.subject,
        "session": ctx.session,
        "runs": rows,
        "drop_last_trs": drop,
        "estimated_float64_input_gb": estimated_bytes / (1024**3),
        "configured_max_memory_gb": ctx.config.data["execution"]["max_memory_gb"],
        "issues": issues,
    }
    report_path = _write_json(
        Path(ctx.outputs["qc_dir"]) / "glm_input_validation.json", report
    )
    if not report["valid"]:
        raise ValueError("GLM input validation failed: " + "; ".join(issues))
    return trs[0], report_path


def _preferred_glm_output(output: Path, fallback_model: str) -> Path:
    typed = output / "TYPED_FITHRF_GLMDENOISE_RR.npy"
    if typed.exists():
        return typed
    typeb = output / "TYPEB_FITHRF.npy"
    if fallback_model == "typeb_if_typed_missing" and typeb.exists():
        return typeb
    return typed


def _surface_glm_output_dir(ctx: StageContext, hemi: str) -> Path:
    return (
        Path(ctx.outputs["glm_dir"])
        / f"GLMsingle_outputs_{hemi}fs5"
        / "full"
        / ctx.subject
        / "func1pt8mm"
        / ctx.session
    )


def _validate_surface_typed(
    typed: Path, *, expected_vertices: int, expected_trials: int
) -> Dict[str, object]:
    try:
        payload = np.load(typed, allow_pickle=True).item()
    except (OSError, ValueError) as error:
        raise ValueError(f"unreadable GLMsingle surface output: {typed}") from error
    if not isinstance(payload, dict) or "betasmd" not in payload:
        raise ValueError(f"betasmd missing from GLMsingle surface output: {typed}")
    betas = np.asarray(payload["betasmd"])
    expected = (expected_vertices, 1, 1, expected_trials)
    if betas.shape != expected:
        raise ValueError(
            f"GLMsingle surface beta shape {betas.shape} does not match {expected}"
        )
    meanvol = np.asarray(payload.get("meanvol"))
    if meanvol.shape != expected[:-1]:
        raise ValueError(
            f"GLMsingle meanvol shape {meanvol.shape} does not match {expected[:-1]}"
        )
    nonfinite = ~np.isfinite(betas).all(axis=-1)
    if np.any(nonfinite & (meanvol != 0)):
        raise ValueError(
            "surface betas contain NaN or Inf at a nonzero-signal vertex"
        )
    return {
        "shape": list(betas.shape),
        "nonfinite_background_vertices": int(nonfinite.sum()),
        "finite_vertices": int((~nonfinite).sum()),
        "output": str(typed),
        "output_size_bytes": typed.stat().st_size,
    }


def _glmsingle_surface(ctx: StageContext) -> List[Path]:
    from glmsingle.glmsingle import GLM_single

    config = ctx.config.data["glm"]
    design_config = config["design"]
    design_runs, _ = load_design_runs(
        design_config["path"], design_config["selected_run_indices"]
    )
    condition_indices = np.arange(design_runs[0].shape[1])
    if design_config.get("drop_inactive_conditions", False):
        design_runs, condition_indices = remove_inactive_conditions(design_runs)
    trial_counts = [int(np.count_nonzero(design)) for design in design_runs]
    expected_trials = int(sum(trial_counts))
    condition_trial_counts = np.sum(
        np.stack([np.count_nonzero(design, axis=0) for design in design_runs]),
        axis=0,
    )
    runs = ctx.config.data["selection"]["runs"]
    hemispheres = config["hemispheres"]
    functional_by_hemi = {
        hemi: [_surface_functional_path(ctx, run, hemi) for run in runs]
        for hemi in hemispheres
    }
    for hemi, functional in functional_by_hemi.items():
        validate_design_alignment(
            design_runs,
            functional,
            int(config["drop_last_trs"]),
            run_labels=runs,
            expected_events_per_run=ctx.config.data["beta_extraction"]["stimuli_per_run"],
        )
    tr, input_report = _validate_glm_inputs(
        ctx, design_runs, functional_by_hemi[hemispheres[0]]
    )
    options = {
        "wantlibrary": int(bool(config["options"]["wantlibrary"])),
        "wantglmdenoise": int(bool(config["options"]["wantglmdenoise"])),
        "wantfracridge": int(bool(config["options"]["wantfracridge"])),
        "wantfileoutputs": [0, 1, 0, 1],
        "wantmemoryoutputs": [0, 0, 0, 1],
    }

    completed: List[Path] = [input_report]
    hemisphere_reports = []
    for hemi in hemispheres:
        functional = functional_by_hemi[hemi]
        output = _surface_glm_output_dir(ctx, hemi)
        figures = output / "figures"
        output.parent.mkdir(parents=True, exist_ok=True)
        typeb = output / "TYPEB_FITHRF.npy"
        condition_path = output / "condition_indices.npy"
        execution_report = (
            Path(ctx.outputs["qc_dir"]) / f"glm_execution_{hemi}.json"
        )
        selected = _preferred_glm_output(output, config["fallback_model"])
        recovered = selected.exists() and condition_path.exists() and not ctx.overwrite
        duration = None
        quarantined_output = None
        if not recovered:
            if output.exists():
                quarantined_output = output.with_name(
                    f"{output.name}.incomplete-{time.time_ns()}"
                )
                output.rename(quarantined_output)
            data_runs = []
            drop = int(config["drop_last_trs"])
            for run, path in zip(runs, functional):
                data = nib.load(str(path)).get_fdata().squeeze()
                if data.ndim != 2:
                    raise ValueError(
                        f"run-{run} {hemi}: expected (vertices, time), got {data.shape}"
                    )
                data = data[..., :-drop] if drop else data
                if not np.isfinite(data).all():
                    raise ValueError(
                        f"run-{run} {hemi}: functional surface contains NaN or Inf"
                    )
                data_runs.append(data)
            started = time.monotonic()
            model = GLM_single(options)
            with warnings.catch_warnings():
                # GetGLM_beta_test_typeA.py globally suppresses warnings.
                warnings.simplefilter("ignore")
                model.fit(
                    design_runs,
                    data_runs,
                    float(config["stimdur"]),
                    tr,
                    outputdir=str(output),
                    figuredir=str(figures),
                )
            duration = time.monotonic() - started
            np.save(condition_path, condition_indices)
            selected = _preferred_glm_output(output, config["fallback_model"])
            _require([selected, condition_path], f"glmsingle {hemi}")

        first_shape = nib.load(str(functional[0])).shape
        beta_validation = _validate_surface_typed(
            selected,
            expected_vertices=int(first_shape[0]),
            expected_trials=expected_trials,
        )
        hemi_report = {
            "valid": True,
            "mode": "surface_first",
            "hemisphere": hemi,
            "subject": ctx.subject,
            "session": ctx.session,
            "runs": runs,
            "functional_inputs": [str(path) for path in functional],
            "functional_input_dtype": "float64 via nibabel.get_fdata()",
            "functional_smoothed_before_glm": False,
            "repetition_time": tr,
            "stimulus_duration": float(config["stimdur"]),
            "drop_last_trs": int(config["drop_last_trs"]),
            "retained_condition_columns": int(condition_indices.size),
            "trials": expected_trials,
            "trials_per_run": trial_counts,
            "condition_columns_repeated_across_trials": int(
                np.count_nonzero(condition_trial_counts > 1)
            ),
            "options": options,
            "duration_seconds": duration,
            "recovered_existing_output": recovered,
            "quarantined_incomplete_output": (
                str(quarantined_output) if quarantined_output else None
            ),
            "model_source": selected.name,
            "fallback_to_typeb": selected == typeb,
            "warnings": "ignored to match GetGLM_beta_test_typeA.py",
            **beta_validation,
        }
        _write_json(execution_report, hemi_report)
        hemisphere_reports.append(hemi_report)
        completed.extend([selected, condition_path, execution_report])

    summary = _write_json(
        Path(ctx.outputs["qc_dir"]) / "glm_execution.json",
        {
            "valid": True,
            "mode": "surface_first",
            "subject": ctx.subject,
            "session": ctx.session,
            "hemisphere_order": hemispheres,
            "hemispheres": hemisphere_reports,
        },
    )
    completed.append(summary)
    return completed


def glmsingle(ctx: StageContext) -> List[Path]:
    if _processing_mode(ctx) == "surface_first":
        return _glmsingle_surface(ctx)

    from glmsingle.glmsingle import GLM_single

    config = ctx.config.data["glm"]
    design_config = config["design"]
    design_runs, _ = load_design_runs(
        design_config["path"], design_config["selected_run_indices"]
    )
    condition_indices = np.arange(design_runs[0].shape[1])
    if design_config.get("drop_inactive_conditions", False):
        design_runs, condition_indices = remove_inactive_conditions(design_runs)
    functional = _glm_functional_paths(ctx)
    validate_design_alignment(
        design_runs,
        functional,
        int(config["drop_last_trs"]),
        run_labels=ctx.config.data["selection"]["runs"],
        expected_events_per_run=ctx.config.data["beta_extraction"]["stimuli_per_run"],
    )
    tr, input_report = _validate_glm_inputs(ctx, design_runs, functional)

    output = Path(ctx.outputs["glm_dir"]) / ctx.subject / ctx.session
    figures = output / "figures"
    output.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)
    typeb = output / "TYPEB_FITHRF.npy"
    selected = _preferred_glm_output(output, config["fallback_model"])
    condition_path = output / "condition_indices.npy"
    execution_report = Path(ctx.outputs["qc_dir"]) / "glm_execution.json"
    completed = [selected, condition_path, input_report, execution_report]
    options = {
        "wantlibrary": int(bool(config["options"]["wantlibrary"])),
        "wantglmdenoise": int(bool(config["options"]["wantglmdenoise"])),
        "wantfracridge": int(bool(config["options"]["wantfracridge"])),
        "wantfileoutputs": [0, 1, 0, 1],
        "wantmemoryoutputs": [0, 0, 0, 1],
    }
    trial_counts = [int(np.count_nonzero(design)) for design in design_runs]
    condition_trial_counts = np.sum(
        np.stack([np.count_nonzero(design, axis=0) for design in design_runs]), axis=0
    )

    def validate_beta_output() -> List[int]:
        try:
            payload = np.load(selected, allow_pickle=True).item()
        except (OSError, ValueError) as error:
            raise ValueError(f"unreadable GLMsingle beta output: {selected}") from error
        if not isinstance(payload, dict) or "betasmd" not in payload:
            raise ValueError(f"betasmd missing from GLMsingle beta output: {selected}")
        betas = np.asarray(payload["betasmd"])
        expected = (*nib.load(str(functional[0])).shape[:3], sum(trial_counts))
        if betas.shape != expected:
            raise ValueError(
                f"GLMsingle beta shape {betas.shape} does not match expected {expected}"
            )
        meanvol = np.asarray(payload.get("meanvol"))
        if meanvol.shape != betas.shape[:-1]:
            raise ValueError(
                f"GLMsingle meanvol shape {meanvol.shape} does not match beta space "
                f"{betas.shape[:-1]}"
            )
        nonfinite_voxels = ~np.isfinite(betas).all(axis=-1)
        nonfinite_signal_voxels = nonfinite_voxels & (meanvol != 0)
        if nonfinite_signal_voxels.any():
            raise ValueError(
                "GLMsingle betas contain NaN or Inf in nonzero-signal voxels"
            )
        return {
            "shape": list(betas.shape),
            "nonfinite_background_voxels": int(nonfinite_voxels.sum()),
            "finite_signal_voxels": int((~nonfinite_voxels).sum()),
        }

    def write_execution_report(
        *, duration_seconds: Optional[float], recovered: bool, warning_rows: List[dict]
    ) -> None:
        beta_validation = validate_beta_output()
        _write_json(
            execution_report,
            {
                "valid": True,
                "subject": ctx.subject,
                "session": ctx.session,
                "runs": ctx.config.data["selection"]["runs"],
                "repetition_time": tr,
                "stimulus_duration": float(config["stimdur"]),
                "retained_condition_columns": int(condition_indices.size),
                "trials": int(sum(trial_counts)),
                "trials_per_run": trial_counts,
                "condition_columns_repeated_across_trials": int(
                    np.count_nonzero(condition_trial_counts > 1)
                ),
                "options": options,
                "duration_seconds": duration_seconds,
                "recovered_existing_output": recovered,
                "model_source": selected.name,
                "fallback_to_typeb": selected == typeb,
                "warnings": warning_rows,
                "beta_shape": beta_validation["shape"],
                "nonfinite_background_voxels": beta_validation[
                    "nonfinite_background_voxels"
                ],
                "finite_signal_voxels": beta_validation["finite_signal_voxels"],
                "output": str(selected),
                "output_size_bytes": selected.stat().st_size,
            },
        )

    if all(path.exists() for path in completed) and not ctx.overwrite:
        return completed

    data_runs = []
    drop = int(config["drop_last_trs"])
    for run, path in zip(ctx.config.data["selection"]["runs"], functional):
        data = nib.load(str(path)).get_fdata()
        data = data[..., :-drop] if drop else data
        if not np.isfinite(data).all():
            raise ValueError(f"run-{run}: functional data contains NaN or Inf")
        data_runs.append(data)

    started = time.monotonic()
    model = GLM_single(options)
    with warnings.catch_warnings(record=True) as captured:
        warnings.simplefilter("default")
        model.fit(
            design_runs,
            data_runs,
            float(config["stimdur"]),
            tr,
            outputdir=str(output),
            figuredir=str(figures),
        )
    np.save(condition_path, condition_indices)
    selected = _preferred_glm_output(output, config["fallback_model"])
    completed = [selected, condition_path, input_report, execution_report]
    _require([selected, condition_path], "glmsingle")
    warning_counts = Counter(
        (item.category.__name__, str(item.message)) for item in captured
    )
    write_execution_report(
        duration_seconds=time.monotonic() - started,
        recovered=False,
        warning_rows=[
            {"category": category, "message": message, "count": count}
            for (category, message), count in warning_counts.items()
        ],
    )
    return completed


def _legacy_surface_beta_root(ctx: StageContext) -> Path:
    return Path(ctx.outputs["surface_dir"]) / "full" / ctx.subject


def _legacy_surface_beta_path(
    ctx: StageContext, hemi: str, *, smoothed: bool
) -> Path:
    space = ctx.config.data["surface"]["space"]
    suffix = "fs5" if space == "fsaverage5" else "fs"
    smoothing = "_sm" if smoothed else ""
    return (
        _legacy_surface_beta_root(ctx)
        / f"{hemi}.betas_session{ctx.session_label}.{suffix}{smoothing}.nii.gz"
    )


def _finalize_surface_glm(ctx: StageContext) -> List[Path]:
    hemispheres = ctx.config.data["glm"]["hemispheres"]
    typed = {
        hemi: _surface_glm_output_dir(ctx, hemi)
        / "TYPED_FITHRF_GLMDENOISE_RR.npy"
        for hemi in hemispheres
    }
    if all(path.exists() for path in typed.values()):
        model_name = "TYPED_FITHRF_GLMDENOISE_RR.npy"
        selected = typed
    else:
        model_name = "TYPEB_FITHRF.npy"
        selected = {
            hemi: _surface_glm_output_dir(ctx, hemi) / model_name
            for hemi in hemispheres
        }
    _require(list(selected.values()), "surface GLMsingle beta export")

    output_root = _legacy_surface_beta_root(ctx)
    output_root.mkdir(parents=True, exist_ok=True)
    first_run = ctx.config.data["selection"]["runs"][0]
    space = ctx.config.data["surface"]["space"]
    fwhm = str(float(ctx.config.data["surface"]["smoothing_fwhm"]))
    artifacts: List[Path] = []
    rows = []
    expected_trials = None
    for hemi in hemispheres:
        reference_path = _surface_functional_path(ctx, first_run, hemi)
        reference = nib.load(str(reference_path))
        payload = np.load(selected[hemi], allow_pickle=True).item()
        if not isinstance(payload, dict) or "betasmd" not in payload:
            raise ValueError(f"betasmd missing from {selected[hemi]}")
        betas = np.asarray(payload["betasmd"])
        if betas.ndim != 4 or betas.shape[:3] != reference.shape[:3]:
            raise ValueError(
                f"{hemi} betas shape {betas.shape} does not match projected "
                f"surface space {reference.shape[:3]}"
            )
        if expected_trials is None:
            expected_trials = int(betas.shape[-1])
        elif betas.shape[-1] != expected_trials:
            raise ValueError("left/right GLMsingle outputs have different trial counts")
        meanvol = np.asarray(payload.get("meanvol"))
        nonfinite = ~np.isfinite(betas).all(axis=-1)
        if meanvol.shape != betas.shape[:-1] or np.any(nonfinite & (meanvol != 0)):
            raise ValueError(
                f"{hemi} GLMsingle betas have invalid non-background values"
            )
        # Preserve GLMsingle background values exactly as historical smooth_fs.py.
        nonfinite_values_preserved = int((~np.isfinite(betas)).sum())

        raw = _legacy_surface_beta_path(ctx, hemi, smoothed=False)
        smooth = _legacy_surface_beta_path(ctx, hemi, smoothed=True)
        if ctx.overwrite or not raw.exists():
            # smooth_fs.py creates a fresh NIfTI with only the projected affine.
            nib.save(nib.Nifti1Image(betas, affine=reference.affine), str(raw))
        if ctx.overwrite or not smooth.exists():
            ctx.runner.run(
                [
                    "mris_fwhm",
                    "--s",
                    space,
                    "--hemi",
                    hemi,
                    "--smooth-only",
                    "--i",
                    str(raw),
                    "--fwhm",
                    fwhm,
                    "--o",
                    str(smooth),
                    "--cortex",
                ]
            )
        smoothed = _surface_array(smooth)
        if smoothed.shape[1] != expected_trials:
            raise ValueError(
                f"{hemi} smoothed beta output is invalid: {smoothed.shape}"
            )
        smoothed_nonfinite_values = int((~np.isfinite(smoothed)).sum())
        artifacts.extend([raw, smooth])
        rows.append(
            {
                "hemisphere": hemi,
                "glm_output": str(selected[hemi]),
                "reference": str(reference_path),
                "raw": str(raw),
                "smoothed": str(smooth),
                "shape": list(betas.shape),
                "nonfinite_background_vertices_before_smoothing": int(
                    nonfinite.sum()
                ),
                "nonfinite_background_values_preserved": nonfinite_values_preserved,
                "nonfinite_values_after_smoothing": smoothed_nonfinite_values,
                "finite_after_smoothing": smoothed_nonfinite_values == 0,
            }
        )

    report = _write_json(
        Path(ctx.outputs["qc_dir"]) / "surface_validation.json",
        {
            "valid": True,
            "mode": "surface_first",
            "subject": ctx.subject,
            "session": ctx.session,
            "space": space,
            "smoothing_fwhm": float(fwhm),
            "model_source": model_name,
            "fallback_applied_to_both_hemispheres": model_name == "TYPEB_FITHRF.npy",
            "hemisphere_order": hemispheres,
            "trials": expected_trials,
            "hemispheres": rows,
        },
    )
    _require([*artifacts, report], "surface beta export and smoothing")
    return [*artifacts, report]


def volume_to_surface(ctx: StageContext) -> List[Path]:
    if _processing_mode(ctx) == "surface_first":
        return _finalize_surface_glm(ctx)

    glm_output = Path(ctx.outputs["glm_dir"]) / ctx.subject / ctx.session
    glm_file = _preferred_glm_output(
        glm_output, ctx.config.data["glm"]["fallback_model"]
    )
    _require([glm_file], "volume-to-surface GLMsingle beta input")
    payload = np.load(glm_file, allow_pickle=True).item()
    if "betasmd" not in payload:
        raise KeyError(f"betasmd missing from {glm_file}")
    reference = (
        Path(ctx.outputs["preproc_dir"])
        / ctx.subject
        / ctx.session
        / f"run-{ctx.config.data['selection']['runs'][0]}"
        / "f_downsampled.nii.gz"
    )
    reference_image = nib.load(str(reference))
    betas = np.asarray(payload["betasmd"])
    nonfinite_beta_voxels = int((~np.isfinite(betas).all(axis=-1)).sum())
    # Preserve the historical volume-to-surface workflow's relative layout.
    # The configured surface_dir replaces only the old results root.
    glm_name = (
        "betas_fithrf_GLMdenoise_RR"
        if glm_file.name == "TYPED_FITHRF_GLMDENOISE_RR.npy"
        else "betas_fithrf"
    )
    session_label = ctx.session_label
    subject_output = Path(ctx.outputs["surface_dir"]) / ctx.subject
    beta_output = subject_output / "beta" / glm_name
    native_output = subject_output / "nativesurface" / glm_name
    standard_output = (
        subject_output / ctx.config.data["surface"]["space"] / glm_name
    )
    for directory in (beta_output, native_output, standard_output):
        directory.mkdir(parents=True, exist_ok=True)
    beta_volume = beta_output / f"beta{session_label}.nii.gz"
    if not beta_volume.exists() or ctx.overwrite:
        nib.save(
            nib.Nifti1Image(betas, reference_image.affine),
            str(beta_volume),
        )
    preproc_subject = Path(ctx.outputs["preproc_dir"]) / ctx.subject
    registration_dir = preproc_subject / "reg_output"
    register = registration_dir / "register.downsampledfunc.dof6.dat"
    native_register = registration_dir / "register.dof6.dat"
    one_volume = (
        preproc_subject
        / ctx.session
        / "run-01"
        / "f_skip_stc_mc_fm_1vol.nii.gz"
    )
    _require(
        [glm_file, reference, register, native_register, one_volume],
        "volume_to_surface inputs",
    )
    recon_name = ctx.config.data["freesurfer"]["subject_mapping"][ctx.subject]
    space = ctx.config.data["surface"]["space"]
    space_suffix = "fs5" if space == "fsaverage5" else "fs"
    fwhm = str(ctx.config.data["surface"]["smoothing_fwhm"])

    roi_output = preproc_subject / "ROIs"
    roi_output.mkdir(parents=True, exist_ok=True)
    brain_masks: List[Path] = []
    for hemi in ("lh", "rh"):
        brain_mask = roi_output / f"brain_mask.self.{hemi}.nii.gz"
        if ctx.overwrite or not brain_mask.exists():
            ctx.runner.run(
                [
                    "mri_vol2surf",
                    "--mov",
                    str(one_volume),
                    "--reg",
                    str(native_register),
                    "--trgsubject",
                    recon_name,
                    "--interp",
                    "nearest",
                    "--projfrac",
                    "0.5",
                    "--hemi",
                    hemi,
                    "--o",
                    str(brain_mask),
                    "--noreshape",
                    "--cortex",
                ]
            )
            ctx.runner.run(
                [
                    "mri_binarize",
                    "--i",
                    str(brain_mask),
                    "--min",
                    "0.00001",
                    "--o",
                    str(brain_mask),
                ]
            )
        brain_masks.append(brain_mask)

    surface_artifacts: List[Path] = []
    final: List[Path] = []
    for hemi in ("lh", "rh"):
        native = native_output / f"{hemi}.betas_session{session_label}.nii.gz"
        standard = (
            standard_output
            / f"{hemi}.betas_session{session_label}.{space_suffix}.nii.gz"
        )
        smooth = (
            standard_output
            / f"{hemi}.betas_session{session_label}.{space_suffix}.sm.nii.gz"
        )
        if ctx.overwrite or not native.exists():
            ctx.runner.run(
                [
                    "mri_vol2surf",
                    "--mov",
                    str(beta_volume),
                    "--reg",
                    str(register),
                    "--trgsubject",
                    recon_name,
                    "--interp",
                    "trilin",
                    "--projfrac",
                    "0.5",
                    "--hemi",
                    hemi,
                    "--o",
                    str(native),
                    "--noreshape",
                    "--cortex",
                ]
            )
        if ctx.overwrite or not standard.exists():
            ctx.runner.run(
                [
                    "mri_surf2surf",
                    "--sval",
                    str(native),
                    "--srcsubject",
                    recon_name,
                    "--trgsubject",
                    space,
                    "--hemi",
                    hemi,
                    "--tval",
                    str(standard),
                    "--cortex",
                ]
            )
        if ctx.overwrite or not smooth.exists():
            ctx.runner.run(
                [
                    "mris_fwhm",
                    "--s",
                    space,
                    "--hemi",
                    hemi,
                    "--smooth-only",
                    "--i",
                    str(standard),
                    "--fwhm",
                    fwhm,
                    "--o",
                    str(smooth),
                    "--cortex",
                ]
            )
        surface_artifacts.extend([native, standard, smooth])
        final.append(smooth)
    _require([beta_volume, *brain_masks, *surface_artifacts], "volume_to_surface")
    expected_trials = int(betas.shape[-1])
    hemispheres = []
    for hemi, smooth in zip(("lh", "rh"), final):
        array = _surface_array(smooth)
        if array.shape[1] != expected_trials:
            raise ValueError(
                f"{hemi} surface has {array.shape[1]} trials; expected {expected_trials}"
            )
        if not np.isfinite(array).all():
            raise ValueError(f"{hemi} smoothed surface betas contain NaN or Inf")
        hemispheres.append(
            {
                "hemisphere": hemi,
                "path": str(smooth),
                "shape": list(array.shape),
                "finite": True,
            }
        )
    report = _write_json(
        Path(ctx.outputs["qc_dir"]) / "surface_validation.json",
        {
            "valid": True,
            "subject": ctx.subject,
            "session": ctx.session,
            "space": space,
            "smoothing_fwhm": float(fwhm),
            "trials": expected_trials,
            "nonfinite_beta_voxels_preserved": nonfinite_beta_voxels,
            "brain_masks": [str(path) for path in brain_masks],
            "hemispheres": hemispheres,
        },
    )
    return [beta_volume, *brain_masks, *surface_artifacts, report]


def _surface_array(path: Path) -> np.ndarray:
    data = np.asarray(nib.load(str(path)).get_fdata()).squeeze()
    if data.ndim == 1:
        data = data[:, None]
    if data.ndim != 2:
        raise ValueError(
            f"expected 2D surface data after squeeze, got {data.shape} from {path}"
        )
    return data


def mask_betas(ctx: StageContext) -> List[Path]:
    space = ctx.config.data["surface"]["space"]
    glm_name = "betas_fithrf_GLMdenoise_RR"
    session_label = ctx.session_label
    space_suffix = "fs5" if space == "fsaverage5" else "fs"
    hemispheres = ctx.config.data["glm"]["hemispheres"]
    if _processing_mode(ctx) == "surface_first":
        surface_paths = [
            _legacy_surface_beta_path(ctx, hemi, smoothed=True)
            for hemi in hemispheres
        ]
    else:
        glm_output = Path(ctx.outputs["glm_dir"]) / ctx.subject / ctx.session
        glm_file = _preferred_glm_output(
            glm_output, ctx.config.data["glm"]["fallback_model"]
        )
        glm_name = (
            "betas_fithrf_GLMdenoise_RR"
            if glm_file.name == "TYPED_FITHRF_GLMDENOISE_RR.npy"
            else "betas_fithrf"
        )
        surface = Path(ctx.outputs["surface_dir"]) / ctx.subject / space / glm_name
        surface_paths = [
            surface
            / f"{hemi}.betas_session{session_label}.{space_suffix}.sm.nii.gz"
            for hemi in hemispheres
        ]
    arrays = [_surface_array(path) for path in surface_paths]
    data = np.concatenate(arrays, axis=0)
    mask_template = ctx.config.data["surface"]["mask"]
    masks = [
        np.asarray(nib.load(mask_template.format(hemi=hemi)).get_fdata()).squeeze() != 0
        for hemi in hemispheres
    ]
    for hemi, array, hemi_mask in zip(hemispheres, arrays, masks):
        if hemi_mask.ndim != 1 or hemi_mask.shape[0] != array.shape[0]:
            raise ValueError(
                f"{hemi} mask shape {hemi_mask.shape} does not match surface "
                f"vertices {array.shape[0]}"
            )
    mask = np.concatenate(masks)
    if mask.shape[0] != data.shape[0]:
        raise ValueError(
            f"surface mask has {mask.shape[0]} vertices but beta data has {data.shape[0]}"
        )
    extraction = ctx.config.data["beta_extraction"]
    num_runs = len(ctx.config.data["selection"]["runs"])
    configured_counts = extraction["stimuli_per_run"]
    design_config = ctx.config.data["glm"]["design"]
    design_path = Path(design_config["path"])
    design_runs = None
    actual_counts = None
    if configured_counts == "from_design" or design_path.is_file():
        design_runs, _ = load_design_runs(
            design_path, design_config["selected_run_indices"]
        )
        actual_counts = [int(np.count_nonzero(run)) for run in design_runs]
    if configured_counts == "from_design":
        if actual_counts is None:
            raise ValueError("from_design trial counting requires a readable design")
        trial_counts = actual_counts
    else:
        trial_counts = stimuli_per_run_counts(num_runs, configured_counts)
        if actual_counts is not None and trial_counts != actual_counts:
            raise ValueError(
                f"configured per-run trial counts {trial_counts} do not match "
                f"the design {actual_counts}"
            )
    keep = trial_keep_mask(
        num_runs, trial_counts, extraction["remove_every_n"]
    )
    if keep.shape[0] != data.shape[1]:
        raise ValueError(
            f"design-derived trial rule expects {keep.shape[0]} betas but "
            f"surface data has {data.shape[1]}"
        )

    retained_condition_ids = None
    if design_runs is not None:
        condition_ids = load_design_condition_ids(design_path)
        if condition_ids is not None:
            condition_columns = chronological_condition_indices(design_runs)
            if condition_columns.shape[0] != data.shape[1]:
                raise ValueError(
                    f"design has {condition_columns.shape[0]} chronological events "
                    f"but surface data has {data.shape[1]} beta columns"
                )
            retained_condition_ids = condition_ids[condition_columns][keep]

    # The historical workflow filters trial columns first, then vertex rows.  The
    # order also preserves its C-contiguous .npy byte representation.
    masked = data[:, keep][mask, :]
    # Preserve the historical workflow's data_type='full' hierarchy and names.
    output = Path(ctx.outputs["masked_beta_dir"]) / "full" / ctx.subject / space
    output.mkdir(parents=True, exist_ok=True)
    beta_path = output / f"session{session_label}_betas.npy"
    metadata_path = output / f"session{session_label}_metadata.npy"
    np.save(beta_path, masked)
    start_stim_idx = int(extraction.get("start_stim_idx", 0))
    metadata = {
        "session": session_label,
        "num_stimuli": int(masked.shape[1]),
        "start_stim_idx": start_stim_idx,
        "end_stim_idx": start_stim_idx + int(masked.shape[1]) - 1,
        "data_shape": tuple(masked.shape),
        "num_vertices": int(masked.shape[0]),
    }
    _save_legacy_object_npy(metadata_path, metadata)
    outputs = [beta_path, metadata_path]
    if retained_condition_ids is not None:
        condition_ids_path = output / f"session{session_label}_condition_ids.npy"
        np.save(condition_ids_path, retained_condition_ids)
        outputs.append(condition_ids_path)
    return outputs


def qc_report(ctx: StageContext) -> List[Path]:
    tasks = ctx.state.status(ctx.run_id)
    return write_preprocessing_qc_report(
        ctx.config,
        run_id=ctx.run_id,
        tasks=tasks,
    )


STAGE_FUNCTIONS: Dict[str, Callable[[StageContext], List[Path]]] = {
    "discover": discover,
    "generate_config": generate_config,
    "validate_config": validate_config,
    "convert_bids": convert_bids,
    "bids_validate": bids_validate,
    "dicom_bids_audit": dicom_bids_audit,
    "anat_fieldmap": anat_fieldmap,
    "freesurfer_prepare": freesurfer_prepare,
    "preprocess_func": preprocess_func,
    "validate_design": validate_design,
    "project_func_surface": project_func_surface,
    "glmsingle": glmsingle,
    "volume_to_surface": volume_to_surface,
    "mask_betas": mask_betas,
    "qc_report": qc_report,
}

STAGE_CONFIG_SECTIONS: Dict[str, Sequence[str]] = {
    "discover": ("dataset", "selection"),
    "generate_config": ("dataset", "outputs", "selection"),
    # Full validation always runs before orchestration. Keeping this audit stage
    # independent of scientific sections lets each downstream stage own its
    # actual dependencies (for example, attaching a design must not invalidate
    # completed image preprocessing).
    "validate_config": ("schema_version",),
    "convert_bids": ("dataset", "outputs", "selection", "conversion"),
    "bids_validate": ("outputs", "selection", "anatomical"),
    "dicom_bids_audit": ("dataset", "outputs", "selection"),
    "anat_fieldmap": ("outputs", "anatomical", "preprocessing"),
    "freesurfer_prepare": ("outputs", "freesurfer", "anatomical"),
    "preprocess_func": (
        "outputs",
        "selection",
        "anatomical",
        "preprocessing",
        "freesurfer",
    ),
    "validate_design": ("outputs", "selection", "glm"),
    "project_func_surface": (
        "outputs",
        "selection",
        "glm",
        "freesurfer",
        "surface",
    ),
    "glmsingle": ("outputs", "selection", "glm", "surface", "execution"),
    "volume_to_surface": ("outputs", "selection", "glm", "freesurfer", "surface"),
    "mask_betas": ("outputs", "selection", "glm", "surface", "beta_extraction"),
    "qc_report": ("outputs", "selection"),
}
