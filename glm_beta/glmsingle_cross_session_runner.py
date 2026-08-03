"""Executable cross-session Type-D GLMsingle experiment."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import uuid
from pathlib import Path
from typing import Callable, Dict, Mapping, Optional, Sequence, Tuple

import nibabel as nib
import numpy as np
from nibabel.filebasedimages import ImageFileError

from fmri_pipeline.commands import CommandRunner
from fmri_pipeline.runtime import SubjectWorkdirLock
from glm_beta.glmsingle_cross_session import (
    EXPERIMENT_PROFILES,
    EXPECTED_MASKED_VERTICES,
    GENERIC_PROFILE,
    HEMISPHERES,
    TYPE_D_FILENAME,
    ExperimentDesign,
    ExperimentError,
    SurfaceRoots,
    _save_npy_atomic,
    _sha256,
    _utc_now,
    _write_json_atomic,
    experiment_summary,
    load_experiment_design,
    normalize_experiment_profile,
    validate_surface_inputs,
)


MANIFEST_SCHEMA_VERSION = 3


class CrossSessionOutputLockError(ExperimentError):
    """Raised when another process owns the cross-session output root."""


def _output_lock_path(output_root: Path) -> Path:
    resolved = Path(output_root).expanduser().resolve()
    if resolved == resolved.parent:
        raise ExperimentError(
            "cross-session output root cannot be the filesystem root"
        )
    return resolved.parent / f".{resolved.name}.cross-session.lock"


def _output_identity(path: Path) -> dict:
    candidate = Path(path).expanduser().resolve()
    stat = candidate.stat()
    return {
        "path": str(candidate),
        "size_bytes": stat.st_size,
        "sha256": _sha256(candidate),
    }


def _identity_matches(path: Path, expected: object) -> bool:
    if not isinstance(expected, Mapping):
        return False
    try:
        current = _output_identity(path)
    except OSError:
        return False
    return all(
        current[key] == expected.get(key)
        for key in ("path", "size_bytes", "sha256")
    )


def _quarantine(path: Path) -> Optional[Path]:
    candidate = Path(path)
    if not candidate.exists():
        return None
    destination = candidate.with_name(
        f"{candidate.name}.invalid-{int(time.time())}-{uuid.uuid4().hex[:8]}"
    )
    candidate.rename(destination)
    return destination


def _load_surface_run(path: Path) -> np.ndarray:
    data = nib.load(str(path)).get_fdata(dtype=np.float32).squeeze()
    if data.ndim != 2:
        raise ExperimentError(
            f"expected (vertices,time), got {data.shape}: {path}"
        )
    if not np.isfinite(data).all():
        raise ExperimentError(f"surface data contains NaN or Inf: {path}")
    return data


def _load_design_info(output_dir: Path) -> dict:
    path = output_dir / "DESIGNINFO.npy"
    try:
        payload = np.load(path, allow_pickle=True).item()
    except (OSError, ValueError) as error:
        raise ExperimentError(f"cannot load GLMsingle design info: {path}") from error
    params = payload.get("params") if isinstance(payload, dict) else None
    if not isinstance(params, dict):
        raise ExperimentError(f"GLMsingle design info has no params: {path}")
    if int(params.get("wantglmdenoise", 0)) != 1:
        raise ExperimentError("GLMsingle silently disabled GLMdenoise")
    if int(params.get("wantfracridge", 0)) != 1:
        raise ExperimentError("GLMsingle silently disabled fractional ridge")
    return payload


def validate_typed_output(
    output_dir: Path, *, expected_vertices: int, expected_trials: int
) -> dict:
    typed_path = output_dir / TYPE_D_FILENAME
    try:
        payload = np.load(typed_path, allow_pickle=True).item()
    except (OSError, ValueError) as error:
        raise ExperimentError(f"cannot load Type-D output: {typed_path}") from error
    required = {"betasmd", "meanvol", "FRACvalue", "pcnum"}
    if not isinstance(payload, dict) or not required.issubset(payload):
        missing = sorted(required - set(payload if isinstance(payload, dict) else ()))
        raise ExperimentError(f"Type-D output is missing fields {missing}")
    betas = np.asarray(payload["betasmd"])
    expected_shape = (expected_vertices, 1, 1, expected_trials)
    if betas.shape != expected_shape:
        raise ExperimentError(
            f"Type-D betas have shape {betas.shape}, expected {expected_shape}"
        )
    meanvol = np.asarray(payload["meanvol"])
    if meanvol.shape != expected_shape[:-1]:
        raise ExperimentError(
            f"Type-D meanvol has shape {meanvol.shape}, "
            f"expected {expected_shape[:-1]}"
        )
    nonfinite = ~np.isfinite(betas).all(axis=-1)
    invalid_signal = nonfinite & (meanvol != 0)
    if invalid_signal.any():
        raise ExperimentError(
            f"Type-D has nonfinite betas at {int(invalid_signal.sum())} "
            "nonzero-signal vertices"
        )
    design_info_path = output_dir / "DESIGNINFO.npy"
    _load_design_info(output_dir)
    return {
        "output": str(typed_path),
        "shape": list(betas.shape),
        "dtype": str(betas.dtype),
        "size_bytes": typed_path.stat().st_size,
        "sha256": _sha256(typed_path),
        "design_info_identity": _output_identity(design_info_path),
        "pcnum": int(np.asarray(payload["pcnum"]).item()),
        "nonfinite_background_vertices": int(nonfinite.sum()),
    }


def _typed_result_matches(
    current: Mapping[str, object], expected: object
) -> bool:
    if not isinstance(expected, Mapping):
        return False
    if any(
        current.get(key) != expected.get(key)
        for key in ("output", "size_bytes", "sha256")
    ):
        return False
    return current.get("design_info_identity") == expected.get(
        "design_info_identity"
    )


def _glm_options(
    experiment: ExperimentDesign, *, chunklen: int, seed: int
) -> Dict[str, object]:
    return {
        "wantlibrary": 1,
        "wantglmdenoise": 1,
        "wantfracridge": 1,
        "wantfileoutputs": [0, 1, 0, 1],
        "wantmemoryoutputs": [0, 0, 0, 0],
        "xvalscheme": [fold.copy() for fold in experiment.xvalscheme],
        "sessionindicator": experiment.session_indicator.copy(),
        "chunklen": int(chunklen),
        "seed": int(seed),
    }


def fit_hemisphere(
    experiment: ExperimentDesign,
    output_root: Path,
    hemisphere: str,
    *,
    chunklen: int,
    seed: int,
    model_factory: Optional[Callable[[dict], object]] = None,
    recovery_identity: Optional[Mapping[str, object]] = None,
    require_identity: bool = False,
) -> dict:
    if hemisphere not in HEMISPHERES:
        raise ValueError(f"unsupported hemisphere: {hemisphere}")
    glm_root = output_root / "glm"
    figure_root = output_root / "glm_figures"
    glm_root.mkdir(parents=True, exist_ok=True)
    figure_root.mkdir(parents=True, exist_ok=True)
    final_output = glm_root / hemisphere
    final_figures = figure_root / hemisphere
    expected_vertices = int(
        nib.load(str(experiment.run_specs[0].path_for(hemisphere))).shape[0]
    )
    quarantined = []
    if final_output.exists():
        try:
            result = validate_typed_output(
                final_output,
                expected_vertices=expected_vertices,
                expected_trials=experiment.trials,
            )
        except ExperimentError:
            if not require_identity:
                raise
        else:
            if not require_identity or _typed_result_matches(
                result, recovery_identity
            ):
                return {"recovered": True, **result}
        quarantined_output = _quarantine(final_output)
        if quarantined_output is not None:
            quarantined.append(str(quarantined_output))
    if final_figures.exists():
        if require_identity:
            quarantined_figures = _quarantine(final_figures)
            if quarantined_figures is not None:
                quarantined.append(str(quarantined_figures))
        else:
            raise ExperimentError(
                f"figures exist without a valid GLM result: {final_figures}"
            )

    token = uuid.uuid4().hex
    temporary_output = glm_root / f".{hemisphere}.tmp-{token}"
    temporary_figures = figure_root / f".{hemisphere}.tmp-{token}"
    data_runs = [
        _load_surface_run(spec.path_for(hemisphere))
        for spec in experiment.run_specs
    ]
    options = _glm_options(experiment, chunklen=chunklen, seed=seed)
    if model_factory is None:
        from glmsingle.glmsingle import GLM_single

        model_factory = GLM_single
    started = time.monotonic()
    model = model_factory(options)
    model.fit(
        [np.asarray(run) for run in experiment.design],
        data_runs,
        experiment.stimdur,
        experiment.tr,
        outputdir=str(temporary_output),
        figuredir=str(temporary_figures),
    )
    del data_runs
    validate_typed_output(
        temporary_output,
        expected_vertices=expected_vertices,
        expected_trials=experiment.trials,
    )
    temporary_figures.rename(final_figures)
    temporary_output.rename(final_output)
    result = validate_typed_output(
        final_output,
        expected_vertices=expected_vertices,
        expected_trials=experiment.trials,
    )
    return {
        "recovered": False,
        "duration_seconds": time.monotonic() - started,
        "quarantined": quarantined,
        **result,
    }


def _surface_array(path: Path, *, expected_trials: int) -> np.ndarray:
    data = np.asarray(nib.load(str(path)).get_fdata()).squeeze()
    if data.ndim == 1:
        data = data[:, None]
    if data.ndim != 2 or data.shape[1] != expected_trials:
        raise ExperimentError(f"invalid surface beta shape {data.shape}: {path}")
    return data


def _validate_surface_beta(
    path: Path, *, expected_vertices: int, expected_trials: int
) -> None:
    image = nib.load(str(path))
    expected = (expected_vertices, 1, 1, expected_trials)
    if image.shape != expected:
        raise ExperimentError(
            f"surface beta has shape {image.shape}, expected {expected}: {path}"
        )


def _recover_surface_beta(
    path: Path,
    *,
    expected_vertices: int,
    expected_trials: int,
    expected_identity: object,
    require_identity: bool,
) -> bool:
    if not path.exists():
        return False
    try:
        _validate_surface_beta(
            path,
            expected_vertices=expected_vertices,
            expected_trials=expected_trials,
        )
    except (
        OSError,
        ExperimentError,
        ImageFileError,
    ):
        if not require_identity:
            raise
    else:
        if not require_identity or _identity_matches(path, expected_identity):
            return True
    _quarantine(path)
    return False


def _save_nifti_atomic(path: Path, data: np.ndarray, affine: np.ndarray) -> None:
    destination = Path(path)
    temporary = destination.with_name(
        f".{destination.name}.tmp-{uuid.uuid4().hex}.nii.gz"
    )
    try:
        nib.save(nib.Nifti1Image(data, affine), str(temporary))
        os.replace(temporary, destination)
    finally:
        try:
            temporary.unlink()
        except FileNotFoundError:
            pass


def smooth_typed_outputs(
    experiment: ExperimentDesign,
    output_root: Path,
    *,
    subjects_dir: Path,
    smoothing_fwhm: float,
    surface_space: str = "fsaverage5",
    command_runner: Optional[CommandRunner] = None,
    recovery_identities: Optional[Mapping[str, object]] = None,
    require_identity: bool = False,
) -> Dict[str, Path]:
    surface_root = output_root / "surface_betas"
    surface_root.mkdir(parents=True, exist_ok=True)
    if command_runner is None:
        freesurfer_home = subjects_dir.parent
        command_runner = CommandRunner(
            output_root / "logs" / "commands.jsonl",
            env={
                "SUBJECTS_DIR": str(subjects_dir),
                "FREESURFER_HOME": str(freesurfer_home),
                "PATH": (
                    f"{freesurfer_home / 'bin'}{os.pathsep}"
                    f"{os.environ.get('PATH', '')}"
                ),
            },
        )
    executable = subjects_dir.parent / "bin" / "mris_fwhm"
    mris_fwhm = str(executable) if executable.is_file() else "mris_fwhm"

    smoothed_paths: Dict[str, Path] = {}
    for hemisphere in HEMISPHERES:
        reference = nib.load(str(experiment.run_specs[0].path_for(hemisphere)))
        vertices = int(reference.shape[0])
        typed_dir = output_root / "glm" / hemisphere
        typed_result = validate_typed_output(
            typed_dir,
            expected_vertices=vertices,
            expected_trials=experiment.trials,
        )
        raw = surface_root / f"{hemisphere}.betas_global.fs5.nii.gz"
        smooth = surface_root / f"{hemisphere}.betas_global.fs5_sm.nii.gz"
        expected_record = (
            recovery_identities.get(hemisphere)
            if isinstance(recovery_identities, Mapping)
            else None
        )
        upstream_matches = (
            isinstance(expected_record, Mapping)
            and expected_record.get("typed_sha256") == typed_result["sha256"]
        )
        raw_identity = (
            expected_record.get("raw")
            if upstream_matches
            else None
        )
        raw_recovered = _recover_surface_beta(
            raw,
            expected_vertices=vertices,
            expected_trials=experiment.trials,
            expected_identity=raw_identity,
            require_identity=require_identity,
        )
        if not raw_recovered:
            _quarantine(smooth)
            typed = np.load(
                typed_dir / TYPE_D_FILENAME, allow_pickle=True
            ).item()
            betas = np.asarray(typed["betasmd"], dtype=np.float32)
            _save_nifti_atomic(
                raw,
                betas,
                reference.affine,
            )
            del betas, typed
        smooth_identity = (
            expected_record.get("smoothed")
            if upstream_matches
            else None
        )
        if not _recover_surface_beta(
            smooth,
            expected_vertices=vertices,
            expected_trials=experiment.trials,
            expected_identity=smooth_identity,
            require_identity=require_identity,
        ):
            temporary_smooth = smooth.with_name(
                f".{smooth.name}.tmp-{uuid.uuid4().hex}.nii.gz"
            )
            command_runner.run(
                [
                    mris_fwhm,
                    "--s",
                    surface_space,
                    "--hemi",
                    hemisphere,
                    "--smooth-only",
                    "--i",
                    str(raw),
                    "--fwhm",
                    str(float(smoothing_fwhm)),
                    "--o",
                    str(temporary_smooth),
                    "--cortex",
                ]
            )
            _validate_surface_beta(
                temporary_smooth,
                expected_vertices=vertices,
                expected_trials=experiment.trials,
            )
            os.replace(temporary_smooth, smooth)
        smoothed_paths[hemisphere] = smooth
    return smoothed_paths


def _load_mask(path: Path, expected_vertices: int) -> np.ndarray:
    if not path.is_file():
        raise ExperimentError(f"surface mask does not exist: {path}")
    mask = np.asarray(nib.load(str(path)).get_fdata()).squeeze() != 0
    if mask.shape != (expected_vertices,):
        raise ExperimentError(
            f"mask shape is {mask.shape}, expected ({expected_vertices},): {path}"
        )
    return mask


def _resolved_mask_paths(
    *,
    subjects_dir: Path,
    surface_space: str,
    mask_paths: Optional[Mapping[str, Path]],
) -> Dict[str, Path]:
    if mask_paths is None:
        return {
            hemisphere: (
                subjects_dir
                / surface_space
                / "label"
                / f"{hemisphere}.nsdgeneral.mgz"
            ).expanduser().resolve()
            for hemisphere in HEMISPHERES
        }
    missing = [hemisphere for hemisphere in HEMISPHERES if hemisphere not in mask_paths]
    if missing:
        raise ExperimentError(
            "surface mask mapping is missing hemispheres: " + ", ".join(missing)
        )
    return {
        hemisphere: Path(mask_paths[hemisphere]).expanduser().resolve()
        for hemisphere in HEMISPHERES
    }


def validate_mask_inputs(
    experiment: ExperimentDesign,
    *,
    subjects_dir: Path,
    surface_space: str,
    mask_paths: Optional[Mapping[str, Path]] = None,
) -> dict:
    resolved = _resolved_mask_paths(
        subjects_dir=subjects_dir,
        surface_space=surface_space,
        mask_paths=mask_paths,
    )
    rows = []
    selected_vertices = 0
    for hemisphere in HEMISPHERES:
        vertices = int(
            nib.load(str(experiment.run_specs[0].path_for(hemisphere))).shape[0]
        )
        path = resolved[hemisphere]
        mask = _load_mask(path, vertices)
        selected = int(mask.sum())
        selected_vertices += selected
        stat = path.stat()
        rows.append(
            {
                "hemisphere": hemisphere,
                "path": str(path),
                "vertices": vertices,
                "selected_vertices": selected,
                "size_bytes": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
                "sha256": _sha256(path),
            }
        )
    if (
        experiment.profile != GENERIC_PROFILE
        and selected_vertices != EXPECTED_MASKED_VERTICES
    ):
        raise ExperimentError(
            f"surface masks select {selected_vertices} vertices, expected "
            f"{EXPECTED_MASKED_VERTICES}"
        )
    return {
        "valid": True,
        "surface_space": surface_space,
        "selected_vertices": selected_vertices,
        "inputs": rows,
        "paths": resolved,
    }


def _save_float64_once(
    path: Path, value: np.ndarray, expected_shape: Tuple[int, ...]
) -> None:
    array = np.asarray(value, dtype=np.float64)
    if array.shape != expected_shape:
        raise ExperimentError(
            f"refusing to save {array.shape}, expected {expected_shape}: {path}"
        )
    if path.exists():
        try:
            existing = np.load(path, mmap_mode="r")
        except (OSError, ValueError) as error:
            raise ExperimentError(f"cannot read existing output: {path}") from error
        if existing.shape != expected_shape or existing.dtype != np.float64:
            raise ExperimentError(
                f"existing output has shape/dtype {existing.shape}/"
                f"{existing.dtype}, expected {expected_shape}/float64: {path}"
            )
        if not np.isfinite(existing).all() or not np.array_equal(existing, array):
            raise ExperimentError(f"existing output content disagrees: {path}")
        return
    _save_npy_atomic(path, array)


def export_masked_betas(
    experiment: ExperimentDesign,
    output_root: Path,
    smoothed_paths: Mapping[str, Path],
    *,
    subjects_dir: Path,
    subject: str,
    surface_space: str = "fsaverage5",
    mask_paths: Optional[Mapping[str, Path]] = None,
) -> dict:
    resolved_masks = _resolved_mask_paths(
        subjects_dir=subjects_dir,
        surface_space=surface_space,
        mask_paths=mask_paths,
    )
    masked_parts = []
    used_mask_paths = []
    for hemisphere in HEMISPHERES:
        surface = _surface_array(
            smoothed_paths[hemisphere], expected_trials=experiment.trials
        )
        mask_path = resolved_masks[hemisphere]
        mask = _load_mask(mask_path, surface.shape[0])
        masked_parts.append(surface[mask, :])
        used_mask_paths.append(mask_path)
        del surface, mask
    masked = np.concatenate(masked_parts, axis=0).astype(np.float64, copy=False)
    del masked_parts
    if not np.isfinite(masked).all():
        raise ExperimentError("masked Type-D betas contain NaN or Inf")
    if (
        experiment.profile != GENERIC_PROFILE
        and masked.shape[0] != EXPECTED_MASKED_VERTICES
    ):
        raise ExperimentError(
            f"masked betas have shape {masked.shape}, expected "
            f"({EXPECTED_MASKED_VERTICES}, {experiment.trials})"
        )

    destination = (
        output_root / "masked_betas" / "full" / subject / surface_space
    )
    destination.mkdir(parents=True, exist_ok=True)
    global_path = destination / "global_betas.npy"
    _save_float64_once(global_path, masked, tuple(masked.shape))

    session_outputs = []
    for offset in experiment.session_offsets:
        start = int(offset["start"])
        end = int(offset["end_exclusive"])
        label = str(offset["session"])
        shape = (masked.shape[0], end - start)
        beta_path = destination / f"session{label}_betas.npy"
        metadata_path = destination / f"session{label}_metadata.npy"
        _save_float64_once(beta_path, masked[:, start:end], shape)
        metadata = {
            "session": label,
            "num_stimuli": end - start,
            "start_stim_idx": start,
            "end_stim_idx": end - 1,
            "data_shape": shape,
            "num_vertices": int(masked.shape[0]),
            "model_source": TYPE_D_FILENAME,
        }
        if metadata_path.exists():
            if np.load(metadata_path, allow_pickle=True).item() != metadata:
                raise ExperimentError(
                    f"existing session metadata disagrees: {metadata_path}"
                )
        else:
            _save_npy_atomic(metadata_path, metadata)
        session_outputs.append(
            {
                "session": label,
                "betas": str(beta_path),
                "metadata": str(metadata_path),
                "shape": list(shape),
            }
        )

    condition_means = np.column_stack(
        [
            masked[
                :, np.asarray(indices, dtype=np.int64)[indices >= 0]
            ].mean(axis=1)
            for indices in experiment.condition_trial_indices
        ]
    )
    mean_path = destination / "condition_mean_betas.npy"
    _save_float64_once(
        mean_path,
        condition_means,
        (masked.shape[0], experiment.condition_ids.size),
    )

    metadata_values = {
        "condition_ids.npy": np.asarray(experiment.condition_ids, dtype=str),
        "condition_trial_indices.npy": experiment.condition_trial_indices,
        "condition_repetitions.npy": experiment.condition_repetitions,
        "trial_metadata.npy": np.asarray(experiment.trial_metadata, dtype=object),
        "excluded_trial_metadata.npy": np.asarray(
            experiment.excluded_trial_metadata, dtype=object
        ),
        "run_metadata.npy": np.asarray(experiment.run_metadata, dtype=object),
    }
    for filename, value in metadata_values.items():
        path = destination / filename
        if path.exists():
            existing = np.load(path, allow_pickle=True)
            existing_json = json.dumps(
                existing.tolist(), default=lambda item: item.tolist(), sort_keys=True
            )
            value_json = json.dumps(
                value.tolist(), default=lambda item: item.tolist(), sort_keys=True
            )
            if existing.shape != value.shape or existing_json != value_json:
                raise ExperimentError(f"existing metadata disagrees: {path}")
        else:
            _save_npy_atomic(path, value)

    offsets_path = destination / "session_offsets.json"
    offsets = {
        "model_source": TYPE_D_FILENAME,
        "trial_order": "GLMsingle chronological run/onset order",
        "sessions": list(experiment.session_offsets),
    }
    if offsets_path.exists():
        with offsets_path.open("r", encoding="utf-8") as handle:
            if json.load(handle) != offsets:
                raise ExperimentError(
                    f"existing session offsets disagree: {offsets_path}"
                )
    else:
        _write_json_atomic(offsets_path, offsets)
    return {
        "global_betas": str(global_path),
        "global_shape": list(masked.shape),
        "condition_mean_betas": str(mean_path),
        "condition_mean_shape": list(condition_means.shape),
        "session_outputs": session_outputs,
        "mask_paths": [str(path) for path in used_mask_paths],
        "output_identities": [
            _output_identity(path)
            for path in sorted(destination.iterdir())
            if path.is_file()
        ],
        "session_offsets": str(offsets_path),
    }


def _manifest_identity(
    experiment: ExperimentDesign,
    subject: str,
    subjects_dir: Path,
    chunklen: int,
    seed: int,
    smoothing_fwhm: float,
    surface_space: str,
    surface_check: Mapping[str, object],
    mask_check: Mapping[str, object],
    plan_id: Optional[str],
) -> dict:
    return {
        "analysis": "cross_session_typed_d",
        "profile": experiment.profile,
        "plan_id": plan_id,
        "subject": subject,
        "global_design": str(experiment.source_path),
        "global_design_sha256": experiment.source_sha256,
        "functional_inputs": surface_check["inputs"],
        "mask_inputs": mask_check["inputs"],
        "subjects_dir": str(subjects_dir.resolve()),
        "chunklen": int(chunklen),
        "seed": int(seed),
        "smoothing_fwhm": float(smoothing_fwhm),
        "surface_space": surface_space,
        "tr": experiment.tr,
        "stimdur": experiment.stimdur,
        "xvalscheme": [fold.tolist() for fold in experiment.xvalscheme],
        "session_indicator": experiment.session_indicator.tolist(),
    }


def _initialize_manifest(
    output_root: Path,
    identity: dict,
    summary: dict,
    surface_check: dict,
    mask_check: Optional[dict] = None,
) -> Tuple[Path, dict]:
    output_root.mkdir(parents=True, exist_ok=True)
    path = output_root / "analysis_manifest.json"
    if path.exists():
        with path.open("r", encoding="utf-8") as handle:
            manifest = json.load(handle)
        if manifest.get("schema_version") != MANIFEST_SCHEMA_VERSION:
            raise ExperimentError(
                "analysis manifest schema is incompatible: "
                f"expected {MANIFEST_SCHEMA_VERSION}, found "
                f"{manifest.get('schema_version')!r}: {path}"
            )
        if manifest.get("identity") != identity:
            raise ExperimentError(
                f"output root belongs to a different experiment: {output_root}"
            )
        return path, manifest
    if any(output_root.iterdir()):
        raise ExperimentError(
            f"output root is nonempty and has no manifest: {output_root}"
        )
    manifest = {
        "schema_version": MANIFEST_SCHEMA_VERSION,
        "status": "running",
        "created_at": _utc_now(),
        "updated_at": _utc_now(),
        "identity": identity,
        "input_summary": summary,
        "functional_inputs": surface_check["inputs"],
        "mask_inputs": (mask_check or {}).get("inputs", []),
        "hemispheres": {},
        "surface_betas": {},
        "exports": None,
        "error": None,
    }
    _write_json_atomic(path, manifest)
    return path, manifest


def _update_manifest(path: Path, manifest: dict, **changes: object) -> None:
    manifest.update(changes)
    manifest["updated_at"] = _utc_now()
    _write_json_atomic(path, manifest)


def _run_experiment_unlocked(
    *,
    global_design_path: Path,
    surface_roots: SurfaceRoots,
    output_root: Path,
    subject: str,
    subjects_dir: Path,
    chunklen: int,
    seed: int,
    smoothing_fwhm: float = 4.0,
    profile: str = GENERIC_PROFILE,
    surface_space: str = "fsaverage5",
    mask_paths: Optional[Mapping[str, Path]] = None,
    plan_id: Optional[str] = None,
    prevalidated_experiment: Optional[ExperimentDesign] = None,
    prevalidated_surface_check: Optional[dict] = None,
    prevalidated_mask_check: Optional[dict] = None,
) -> dict:
    profile = normalize_experiment_profile(profile)
    experiment = prevalidated_experiment or load_experiment_design(
        global_design_path, surface_roots, profile=profile
    )
    if experiment.source_path != Path(global_design_path).expanduser().resolve():
        raise ExperimentError("prevalidated experiment uses a different global design")
    if experiment.profile != profile:
        raise ExperimentError("prevalidated experiment uses a different profile")
    surface_check = prevalidated_surface_check or validate_surface_inputs(experiment)
    mask_check = prevalidated_mask_check or validate_mask_inputs(
        experiment,
        subjects_dir=subjects_dir,
        surface_space=surface_space,
        mask_paths=mask_paths,
    )
    summary = experiment_summary(experiment, surface_check)
    summary["mask_vertices"] = mask_check["selected_vertices"]
    identity = _manifest_identity(
        experiment,
        subject,
        subjects_dir,
        chunklen,
        seed,
        smoothing_fwhm,
        surface_space,
        surface_check,
        mask_check,
        plan_id,
    )
    manifest_path, manifest = _initialize_manifest(
        output_root, identity, summary, surface_check, mask_check
    )
    try:
        _update_manifest(manifest_path, manifest, status="running", error=None)
        hemisphere_results = dict(manifest.get("hemispheres") or {})
        for hemisphere in HEMISPHERES:
            hemisphere_results[hemisphere] = fit_hemisphere(
                experiment,
                output_root,
                hemisphere,
                chunklen=chunklen,
                recovery_identity=hemisphere_results.get(hemisphere),
                require_identity=True,
                seed=seed,
            )
            _update_manifest(
                manifest_path, manifest, hemispheres=hemisphere_results
            )
        smoothed = smooth_typed_outputs(
            experiment,
            output_root,
            subjects_dir=subjects_dir,
            smoothing_fwhm=smoothing_fwhm,
            surface_space=surface_space,
            recovery_identities=manifest.get("surface_betas"),
            require_identity=True,
        )
        surface_identities = {}
        for hemisphere in HEMISPHERES:
            raw = (
                output_root
                / "surface_betas"
                / f"{hemisphere}.betas_global.fs5.nii.gz"
            )
            surface_identities[hemisphere] = {
                "typed_sha256": hemisphere_results[hemisphere]["sha256"],
                "raw": _output_identity(raw),
                "smoothed": _output_identity(smoothed[hemisphere]),
            }
        _update_manifest(
            manifest_path, manifest, surface_betas=surface_identities
        )
        exports = export_masked_betas(
            experiment,
            output_root,
            smoothed,
            subjects_dir=subjects_dir,
            subject=subject,
            surface_space=surface_space,
            mask_paths=mask_check["paths"],
        )
        _update_manifest(
            manifest_path,
            manifest,
            status="complete",
            completed_at=_utc_now(),
            exports=exports,
            error=None,
        )
        return {
            "valid": True,
            "profile": experiment.profile,
            "plan_id": plan_id,
            "output_root": str(output_root),
            "manifest": str(manifest_path),
            "hemispheres": hemisphere_results,
            "smoothed_surface_betas": {
                key: str(value) for key, value in smoothed.items()
            },
            "exports": exports,
        }
    except Exception as error:
        _update_manifest(
            manifest_path,
            manifest,
            status="failed",
            error={"type": type(error).__name__, "message": str(error)},
        )
        raise


def run_experiment(
    *,
    global_design_path: Path,
    surface_roots: SurfaceRoots,
    output_root: Path,
    subject: str,
    subjects_dir: Path,
    chunklen: int,
    seed: int,
    smoothing_fwhm: float = 4.0,
    profile: str = GENERIC_PROFILE,
    surface_space: str = "fsaverage5",
    mask_paths: Optional[Mapping[str, Path]] = None,
    plan_id: Optional[str] = None,
    prevalidated_experiment: Optional[ExperimentDesign] = None,
    prevalidated_surface_check: Optional[dict] = None,
    prevalidated_mask_check: Optional[dict] = None,
) -> dict:
    resolved_output_root = Path(output_root).expanduser().resolve()
    lock = SubjectWorkdirLock(
        _output_lock_path(resolved_output_root),
        plan_id=plan_id or "cross-session-unplanned",
        subject=subject,
    )
    try:
        lock.acquire()
    except RuntimeError as error:
        raise CrossSessionOutputLockError(
            f"cross-session output is locked: {resolved_output_root}: {error}"
        ) from error
    try:
        return _run_experiment_unlocked(
            global_design_path=global_design_path,
            surface_roots=surface_roots,
            output_root=resolved_output_root,
            subject=subject,
            subjects_dir=subjects_dir,
            chunklen=chunklen,
            seed=seed,
            smoothing_fwhm=smoothing_fwhm,
            profile=profile,
            surface_space=surface_space,
            mask_paths=mask_paths,
            plan_id=plan_id,
            prevalidated_experiment=prevalidated_experiment,
            prevalidated_surface_check=prevalidated_surface_check,
            prevalidated_mask_check=prevalidated_mask_check,
        )
    finally:
        lock.release()


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Fit cross-session Type-D GLMsingle models and export masked betas."
        )
    )
    parser.add_argument("--global-design", type=Path, required=True)
    parser.add_argument("--surface-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--subject", required=True)
    parser.add_argument(
        "--subjects-dir",
        type=Path,
        default=Path("/usr/local/freesurfer/subjects"),
    )
    parser.add_argument("--chunklen", type=int, default=2500)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--smoothing-fwhm", type=float, default=4.0)
    parser.add_argument("--surface-space", default="fsaverage5")
    parser.add_argument(
        "--profile", choices=EXPERIMENT_PROFILES, default=GENERIC_PROFILE
    )
    parser.add_argument("--validate-only", action="store_true")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _parser().parse_args(argv)
    if args.chunklen <= 0 or args.smoothing_fwhm <= 0:
        raise SystemExit("chunklen and smoothing-fwhm must be positive")
    try:
        if args.validate_only:
            experiment = load_experiment_design(
                args.global_design, args.surface_root, profile=args.profile
            )
            surface_check = validate_surface_inputs(experiment)
            mask_check = validate_mask_inputs(
                experiment,
                subjects_dir=args.subjects_dir.expanduser().resolve(),
                surface_space=args.surface_space,
            )
            summary = experiment_summary(experiment, surface_check)
            summary["mask_vertices"] = mask_check["selected_vertices"]
            print(
                json.dumps(
                    summary,
                    indent=2,
                    ensure_ascii=False,
                )
            )
            return 0
        result = run_experiment(
            global_design_path=args.global_design,
            surface_roots=args.surface_root,
            output_root=args.output_root.expanduser().resolve(),
            subject=args.subject,
            subjects_dir=args.subjects_dir.expanduser().resolve(),
            chunklen=args.chunklen,
            seed=args.seed,
            smoothing_fwhm=args.smoothing_fwhm,
            profile=args.profile,
            surface_space=args.surface_space,
        )
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 0
    except ExperimentError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
