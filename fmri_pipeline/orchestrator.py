"""Linearized DAG orchestration with resumable, signature-aware tasks."""

from __future__ import annotations

import hashlib
import os
import shutil
from importlib import metadata
from pathlib import Path
from typing import Dict, List, Optional

from .commands import CommandRunner
from .config import (
    DEFAULT_FREESURFER_HOME,
    DEFAULT_FSL_DIR,
    DEFAULT_SUBJECTS_DIR,
    PipelineConfig,
)
from .stages import STAGE_CONFIG_SECTIONS, STAGE_FUNCTIONS, StageContext
from .state import StateStore


STAGES = list(STAGE_FUNCTIONS)


def _dataset_fingerprint(root: Path) -> str:
    digest = hashlib.sha256()
    if root.is_file():
        stat = root.stat()
        digest.update(f"{root.name}:{stat.st_size}:{stat.st_mtime_ns}".encode())
        return digest.hexdigest()
    for directory, _, files in os.walk(root):
        for name in sorted(files):
            path = Path(directory) / name
            try:
                stat = path.stat()
            except FileNotFoundError:
                continue
            digest.update(str(path.relative_to(root)).encode())
            digest.update(f":{stat.st_size}:{stat.st_mtime_ns}".encode())
    return digest.hexdigest()


def _implementation_fingerprint() -> str:
    digest = hashlib.sha256()
    package_root = Path(__file__).resolve().parent
    for path in sorted(package_root.glob("*.py")):
        digest.update(path.name.encode())
        digest.update(path.read_bytes())
    return digest.hexdigest()


def _file_fingerprint(path: Path) -> str:
    digest = hashlib.sha256()
    if not path.is_file():
        return "missing"
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _stage_input_fingerprint(config: PipelineConfig, stage: str) -> str:
    content_paths: List[Path] = []
    stat_paths: List[Path] = []
    mode = config.data["glm"]["mode"]
    outputs = config.data["outputs"]
    subject = config.data["selection"]["subjects"][0]
    session = config.data["selection"]["sessions"][0]
    runs = config.data["selection"]["runs"]
    hemispheres = config.data["glm"]["hemispheres"]
    preproc_subject = Path(outputs["preproc_dir"]) / subject

    if stage == "preprocess_func":
        slice_timing = config.data["preprocessing"]["slice_timing"]
        if slice_timing["mode"] == "fixed_file":
            content_paths.append(Path(slice_timing["path"]))
    elif stage == "convert_bids":
        content_paths.append(Path(config.data["conversion"]["dcm2bids_config"]))
    elif stage == "validate_design":
        design_path = config.data["glm"]["design"].get("path")
        if design_path:
            content_paths.append(Path(design_path))
        for run in runs:
            stat_paths.append(
                preproc_subject / session / f"run-{run}" / "f_downsampled.nii.gz"
            )
    elif stage == "project_func_surface":
        if mode == "surface_first":
            for run in runs:
                stat_paths.append(
                    preproc_subject
                    / session
                    / f"run-{run}"
                    / "f_downsampled.nii.gz"
                )
            first_run = runs[0]
            stat_paths.append(
                preproc_subject
                / session
                / f"run-{first_run}"
                / "f_skip_stc_mc_fm_1vol.nii.gz"
            )
            content_paths.extend(
                [
                    preproc_subject / "reg_output" / "register.dof6.dat",
                    preproc_subject
                    / "reg_output"
                    / "register.downsampledfunc.dof6.dat",
                ]
            )
            subjects_dir = Path(config.data["freesurfer"]["subjects_dir"])
            recon_name = config.data["freesurfer"]["subject_mapping"].get(subject, "")
            target = config.data["surface"]["space"]
            for name in (recon_name, target):
                for hemi in hemispheres:
                    for surface_name in ("white", "pial", "sphere.reg"):
                        content_paths.append(
                            subjects_dir / name / "surf" / f"{hemi}.{surface_name}"
                        )
    elif stage == "glmsingle":
        design_path = config.data["glm"]["design"].get("path")
        if design_path:
            content_paths.append(Path(design_path))
        task = config.data["selection"]["tasks"][0]
        for run in runs:
            stat_paths.append(
                Path(outputs["bids_dir"])
                / subject
                / session
                / "func"
                / f"{subject}_{session}_task-{task}_run-{run}_bold.json"
            )
            if mode == "surface_first":
                for hemi in hemispheres:
                    stat_paths.append(
                        Path(outputs["surface_dir"])
                        / "functional"
                        / subject
                        / session
                        / f"run-{run}"
                        / f"{hemi}.func.fs5.nii.gz"
                    )
            else:
                stat_paths.append(
                    preproc_subject
                    / session
                    / f"run-{run}"
                    / "f_downsampled.nii.gz"
                )
    elif stage == "volume_to_surface":
        if mode == "surface_first":
            first_run = runs[0]
            for hemi in hemispheres:
                glm_root = (
                    Path(outputs["glm_dir"])
                    / f"GLMsingle_outputs_{hemi}fs5"
                    / "full"
                    / subject
                    / "func1pt8mm"
                    / session
                )
                stat_paths.extend(
                    [
                        glm_root / "TYPED_FITHRF_GLMDENOISE_RR.npy",
                        glm_root / "TYPEB_FITHRF.npy",
                        Path(outputs["surface_dir"])
                        / "functional"
                        / subject
                        / session
                        / f"run-{first_run}"
                        / f"{hemi}.func.fs5.nii.gz",
                    ]
                )
        else:
            first_run = runs[0]
            content_paths.extend(
                [
                    Path(outputs["glm_dir"])
                    / subject
                    / session
                    / "TYPED_FITHRF_GLMDENOISE_RR.npy",
                    Path(outputs["glm_dir"])
                    / subject
                    / session
                    / "TYPEB_FITHRF.npy",
                    preproc_subject
                    / "reg_output"
                    / "register.downsampledfunc.dof6.dat",
                ]
            )
            stat_paths.extend(
                [
                    preproc_subject
                    / session
                    / f"run-{first_run}"
                    / "f_downsampled.nii.gz",
                    preproc_subject
                    / session
                    / "run-01"
                    / "f_skip_stc_mc_fm_1vol.nii.gz",
                    preproc_subject / "reg_output" / "register.dof6.dat",
                ]
            )
        subjects_dir = Path(config.data["freesurfer"]["subjects_dir"])
        recon_name = config.data["freesurfer"]["subject_mapping"].get(subject, "")
        target = config.data["surface"]["space"]
        names = (target,) if mode == "surface_first" else (recon_name, target)
        for name in names:
            for hemi in hemispheres:
                for surface_name in ("white", "pial", "sphere.reg"):
                    content_paths.append(
                        subjects_dir / name / "surf" / f"{hemi}.{surface_name}"
                    )
    elif stage == "mask_betas":
        session_label = session.removeprefix("ses-")
        space = config.data["surface"]["space"]
        suffix = "fs5" if space == "fsaverage5" else "fs"
        mask_template = config.data["surface"]["mask"]
        volume_glm_name = "betas_fithrf_GLMdenoise_RR"
        if mode == "volume_first":
            glm_output = Path(outputs["glm_dir"]) / subject / session
            typed = glm_output / "TYPED_FITHRF_GLMDENOISE_RR.npy"
            typeb = glm_output / "TYPEB_FITHRF.npy"
            if (
                not typed.exists()
                and config.data["glm"]["fallback_model"]
                == "typeb_if_typed_missing"
                and typeb.exists()
            ):
                volume_glm_name = "betas_fithrf"
        for hemi in hemispheres:
            if mode == "surface_first":
                beta = (
                    Path(outputs["surface_dir"])
                    / "full"
                    / subject
                    / f"{hemi}.betas_session{session_label}.{suffix}_sm.nii.gz"
                )
            else:
                beta = (
                    Path(outputs["surface_dir"])
                    / subject
                    / space
                    / volume_glm_name
                    / f"{hemi}.betas_session{session_label}.{suffix}.sm.nii.gz"
                )
            content_paths.extend([beta, Path(mask_template.format(hemi=hemi))])

    payload = [
        f"{path.resolve()}=sha256:{_file_fingerprint(path)}"
        for path in content_paths
    ]
    for path in stat_paths:
        try:
            stat = path.stat()
            fingerprint = f"{stat.st_size}:{stat.st_mtime_ns}"
        except FileNotFoundError:
            fingerprint = "missing"
        payload.append(f"{path.resolve()}=stat:{fingerprint}")
    return hashlib.sha256(":".join(payload).encode()).hexdigest()


def dry_run(
    config: PipelineConfig,
    target_stage: str = "validate_design",
    start_stage: Optional[str] = None,
) -> List[Dict[str, object]]:
    stages = selected_stages(target_stage, start_stage)
    return [
        {
            "order": index,
            "stage": stage,
            "task_id": f"{stage}:{config.data['selection']['subjects'][0]}:{config.data['selection']['sessions'][0]}",
            "config_sections": list(STAGE_CONFIG_SECTIONS[stage]),
        }
        for index, stage in enumerate(stages, start=1)
    ]


def selected_stages(
    target_stage: str, start_stage: Optional[str] = None
) -> List[str]:
    if target_stage == "all":
        target_index = len(STAGES) - 1
    elif target_stage in STAGES:
        target_index = STAGES.index(target_stage)
    else:
        raise ValueError(
            f"unknown stage {target_stage!r}; choose from {', '.join(STAGES)} or all"
        )
    if start_stage is None:
        start_index = 0
    elif start_stage in STAGES:
        start_index = STAGES.index(start_stage)
    else:
        raise ValueError(
            f"unknown start stage {start_stage!r}; choose from {', '.join(STAGES)}"
        )
    if start_index > target_index:
        raise ValueError(
            f"start stage {start_stage!r} occurs after target stage {target_stage!r}"
        )
    return STAGES[start_index : target_index + 1]


STAGE_TOOL_COMMANDS = {
    "convert_bids": ("dcm2niix",),
    "bids_validate": ("bids-validator", "npx"),
    "anat_fieldmap": ("bet2", "fast", "fslmaths", "fsl_prepare_fieldmap"),
    "freesurfer_prepare": ("recon-all",),
    "preprocess_func": (
        "slicetimer",
        "mcflirt",
        "epi_reg",
        "applywarp",
        "mri_convert",
        "bbregister",
    ),
    "project_func_surface": (
        "mri_vol2surf",
        "mri_binarize",
        "mri_surf2surf",
    ),
    "volume_to_surface": (
        "mri_vol2surf",
        "mri_binarize",
        "mri_surf2surf",
        "mris_fwhm",
    ),
}
FSL_TOOL_STAGES = {"anat_fieldmap", "preprocess_func"}
FREESURFER_TOOL_STAGES = {
    "freesurfer_prepare",
    "preprocess_func",
    "project_func_surface",
    "volume_to_surface",
}


def tool_environment(
    subjects_dir: Optional[str] = None,
    *,
    fsl_dir: Optional[str] = None,
    freesurfer_home: Optional[str] = None,
) -> Dict[str, str]:
    fsl_root = Path(
        fsl_dir or os.environ.get("FSLDIR") or DEFAULT_FSL_DIR
    ).expanduser().resolve()
    freesurfer_root = Path(
        freesurfer_home
        or os.environ.get("FREESURFER_HOME")
        or DEFAULT_FREESURFER_HOME
    ).expanduser().resolve()
    subjects_root = Path(
        subjects_dir or os.environ.get("SUBJECTS_DIR") or DEFAULT_SUBJECTS_DIR
    ).expanduser().resolve()
    current_path = os.environ.get("PATH", "")
    path_prefix = (
        str(fsl_root / "fslpython/envs/fslpython/bin"),
        str(fsl_root / "bin"),
        str(freesurfer_root / "bin"),
    )
    return {
        "FSLDIR": str(fsl_root),
        "FREESURFER_HOME": str(freesurfer_root),
        "SUBJECTS_DIR": str(subjects_root),
        "FSLOUTPUTTYPE": "NIFTI_GZ",
        "PATH": ":".join([*path_prefix, current_path]),
    }


def runtime_environment(config: PipelineConfig) -> Dict[str, str]:
    execution = config.data["execution"]
    return tool_environment(
        config.data["freesurfer"]["subjects_dir"],
        fsl_dir=execution["fsl_dir"],
        freesurfer_home=execution["freesurfer_home"],
    )


def _command_metadata(command: str, search_path: str) -> str:
    candidate = Path(command).expanduser()
    if candidate.parent == Path("."):
        located = shutil.which(command, path=search_path)
        if located is None:
            return f"{command}=missing"
        candidate = Path(located)
    try:
        resolved = candidate.resolve(strict=True)
        stat = resolved.stat()
    except OSError:
        return f"{command}={candidate}:unreadable"
    return f"{command}={resolved}:{stat.st_size}:{stat.st_mtime_ns}"


def _toolchain_fingerprint(config: PipelineConfig, stage: str) -> str:
    environment = runtime_environment(config)
    commands = list(STAGE_TOOL_COMMANDS.get(stage, ()))
    if stage == "convert_bids":
        commands.append(config.data["conversion"]["command"])
    payload = [
        _command_metadata(command, environment["PATH"])
        for command in sorted(set(commands))
    ]
    if stage in FSL_TOOL_STAGES:
        version = Path(environment["FSLDIR"]) / "etc" / "fslversion"
        payload.append(f"{version}={_file_fingerprint(version)}")
    if stage in FREESURFER_TOOL_STAGES:
        version = Path(environment["FREESURFER_HOME"]) / "build-stamp.txt"
        payload.append(f"{version}={_file_fingerprint(version)}")
    if stage == "glmsingle":
        for package in ("glmsingle", "nibabel", "numpy", "scipy"):
            try:
                package_version = metadata.version(package)
            except metadata.PackageNotFoundError:
                package_version = "missing"
            payload.append(f"python-package:{package}={package_version}")
    return hashlib.sha256("|".join(payload).encode()).hexdigest()


class Orchestrator:
    def __init__(
        self, config: PipelineConfig, *, runner: Optional[CommandRunner] = None
    ):
        self.config = config
        self.state = StateStore(config.state_db)
        self.runner = runner or CommandRunner(
            Path(config.data["outputs"]["logs_dir"]) / "commands.jsonl",
            env=runtime_environment(config),
        )

    def close(self) -> None:
        self.state.close()

    def run(
        self,
        *,
        target_stage: str = "validate_design",
        start_stage: Optional[str] = None,
        run_id: Optional[str] = None,
        force_stage: Optional[str] = None,
    ) -> str:
        self.config.validate_schema()
        stages = selected_stages(target_stage, start_stage)
        requires_native_surface_geometry = "project_func_surface" in stages or (
            self.config.data["glm"]["mode"] == "volume_first"
            and "volume_to_surface" in stages
        )
        self.config.assert_runnable(
            target_stage,
            require_native_surface_geometry=requires_native_surface_geometry,
        )
        if self.config.source is None:
            raise ValueError("orchestration requires a config loaded from disk")
        if force_stage and force_stage not in stages:
            raise ValueError(
                f"force stage {force_stage!r} is not selected by target {target_stage!r}"
            )
        identifier = self.state.create_run(self.config.source, run_id)
        self.config.save(
            Path(self.config.data["outputs"]["qc_dir"])
            / f"resolved_pipeline.{identifier}.yaml"
        )
        context = StageContext(
            self.config,
            self.runner,
            self.state,
            identifier,
            target_stage=target_stage,
            force_stage=force_stage,
        )
        implementation_signature = _implementation_fingerprint()
        chain = (
            _dataset_fingerprint(Path(self.config.data["dataset"]["root"]))
            if start_stage is None
            else hashlib.sha256(f"start:{start_stage}".encode()).hexdigest()
        )
        cascade_rebuild = False
        try:
            for stage in stages:
                sections = STAGE_CONFIG_SECTIONS[stage] or tuple(
                    sorted(self.config.data.keys())
                )
                config_signature = self.config.signature(sections)
                input_signature = _stage_input_fingerprint(self.config, stage)
                toolchain_signature = _toolchain_fingerprint(self.config, stage)
                signature = hashlib.sha256(
                    f"{implementation_signature}:{chain}:{stage}:"
                    f"{config_signature}:{input_signature}:"
                    f"{toolchain_signature}".encode()
                ).hexdigest()
                task_id = f"{stage}:{context.subject}:{context.session}"
                force = (
                    cascade_rebuild
                    or force_stage == stage
                    or (
                        stage == "convert_bids"
                        and self.config.data["conversion"]["overwrite"]
                    )
                    or bool(self.config.data["execution"]["overwrite"])
                )
                if not force and self.state.task_is_reusable(
                    identifier, task_id, signature
                ):
                    chain = signature
                    continue
                if not force:
                    reusable_outputs = self.state.reusable_task_outputs(
                        task_id, signature
                    )
                    if reusable_outputs is not None:
                        self.state.start_task(identifier, task_id, stage, signature)
                        self.state.finish_task(identifier, task_id, reusable_outputs)
                        chain = signature
                        continue
                context.current_stage = stage
                context.rebuild_stage = stage
                self.state.start_task(identifier, task_id, stage, signature)
                try:
                    outputs = STAGE_FUNCTIONS[stage](context)
                    self.state.finish_task(identifier, task_id, outputs)
                except BaseException as error:
                    self.state.fail_task(identifier, task_id, error)
                    raise
                chain = signature
                cascade_rebuild = True
            self.state.set_run_status(identifier, "completed")
            return identifier
        except BaseException:
            self.state.set_run_status(identifier, "failed")
            raise
