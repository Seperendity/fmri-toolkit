import json
import sys
import types
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.stages import (
    StageContext,
    anat_fieldmap,
    dicom_bids_audit,
    glmsingle,
    mask_betas,
    preprocess_func,
    volume_to_surface,
)
from test_config import minimal_config


def test_dicom_audit_checks_series_identity_and_writes_failure_report(tmp_path: Path):
    data = minimal_config(tmp_path)
    config = PipelineConfig.from_dict(data)
    work = Path(data["outputs"]["workdir"])
    func = work / "bids" / "sub-01" / "ses-01" / "func"
    func.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    nib.save(
        nib.Nifti1Image(np.zeros((2, 2, 2, 3), dtype=np.float32), np.eye(4)), bold,
    )
    sidecar = bold.with_name("sub-01_ses-01_task-visual_run-01_bold.json")
    metadata = {
        "SeriesNumber": 6,
        "SeriesDescription": "TASK1_bold_AP",
        "ProtocolName": "TASK1_bold_AP",
        "RepetitionTime": 1.5,
        "EffectiveEchoSpacing": 0.000275003,
        "PhaseEncodingDirection": "j-",
        "SliceTiming": [0.0, 0.5],
    }
    sidecar.write_text(json.dumps(metadata), encoding="utf-8")
    manifest = {
        "series": [
            {
                "series_number": 6,
                "kind": "bold",
                "description": "TASK1_bold_AP",
                "protocol": "TASK1_bold_AP",
                "file_count": 3,
                "repetition_time": 1.5,
                "effective_echo_spacing": 0.000275003,
                "phase_encoding_direction": "j-",
                "slice_timing_count": 2,
            }
        ],
        "run_mapping": [{"run": "01", "series_number": 6, "selected": True}],
    }
    work.mkdir(parents=True, exist_ok=True)
    (work / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    context = StageContext(config, None, None, "run")

    report_path = dicom_bids_audit(context)[0]
    assert json.loads(report_path.read_text())["valid"] is True

    metadata["SeriesNumber"] = 7
    sidecar.write_text(json.dumps(metadata), encoding="utf-8")
    with pytest.raises(ValueError, match="series_number"):
        dicom_bids_audit(context)
    failed = json.loads(report_path.read_text())
    assert failed["valid"] is False
    assert failed["runs"][0]["checks"]["series_number"] is False


def test_dicom_audit_rejects_duplicate_run_mapping(tmp_path: Path):
    data = minimal_config(tmp_path)
    config = PipelineConfig.from_dict(data)
    work = Path(data["outputs"]["workdir"])
    work.mkdir(parents=True)
    manifest = {
        "series": [
            {"kind": "bold", "series_number": 6},
            {"kind": "bold", "series_number": 7},
        ],
        "run_mapping": [
            {"run": "01", "series_number": 6, "selected": True},
            {"run": "01", "series_number": 7, "selected": False},
        ],
    }
    (work / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    context = StageContext(config, None, None, "run")
    with pytest.raises(ValueError, match="duplicate run labels"):
        dicom_bids_audit(context)
    report = json.loads(
        (Path(data["outputs"]["qc_dir"]) / "dicom_bids_audit.json").read_text()
    )
    assert report["valid"] is False


def test_anat_fieldmap_reuses_shared_anatomy_outputs(tmp_path: Path):
    data = minimal_config(tmp_path)
    shared = tmp_path / "shared_anat"
    t1 = tmp_path / "sub-01_ses-01_T1w.nii.gz"
    t1.write_bytes(b"t1")
    data["anatomical"]["t1_selector"] = {
        "strategy": "shared_session_preprocessed",
        "source_session": "ses-01",
        "t1_path": str(t1),
        "preproc_dir": str(shared),
    }
    config = PipelineConfig.from_dict(data)
    for name in (
        "T1_brain.nii.gz",
        "T1_brain_mixeltype.nii.gz",
        "T1_brain_pve_0.nii.gz",
        "T1_brain_pve_1.nii.gz",
        "T1_brain_pve_2.nii.gz",
        "T1_brain_pveseg.nii.gz",
        "T1_brain_restore.nii.gz",
        "T1_brain_seg.nii.gz",
        "T1_wmseg.nii.gz",
        "T1_gm_mask.nii.gz",
    ):
        path = shared / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"shared")
    fmap = Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-01" / "fmap"
    fmap.mkdir(parents=True)
    for suffix in ("magnitude1", "phasediff"):
        (fmap / f"sub-01_ses-01_{suffix}.nii.gz").write_bytes(b"bids")
    output = (
        Path(data["outputs"]["preproc_dir"]) / "sub-01" / "ses-01" / "anat_fieldmap"
    )
    for name in (
        "fmap_mag_brain1.nii.gz",
        "fmap_mag_brain.nii.gz",
        "fmap_rads.nii.gz",
    ):
        path = output / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"session")

    outputs = anat_fieldmap(StageContext(config, None, None, "run"))
    assert shared / "T1_brain.nii.gz" in outputs
    assert output / "fmap_rads.nii.gz" in outputs


def test_glmsingle_validates_inputs_and_writes_execution_qc(
    tmp_path: Path, monkeypatch
):
    data = minimal_config(tmp_path)
    design = np.zeros((1, 1, 5, 4), dtype=np.float32)
    design[0, 0, 1, 1] = 1
    design[0, 0, 3, 3] = 1
    design_path = tmp_path / "design.npy"
    np.save(design_path, design)
    data["glm"]["design"] = {
        "provider": "external_npy",
        "path": str(design_path),
        "selected_run_indices": [0],
        "drop_inactive_conditions": False,
    }
    data["glm"]["options"] = {
        "wantlibrary": True,
        "wantglmdenoise": True,
        "wantfracridge": True,
    }

    preproc = (
        Path(data["outputs"]["preproc_dir"])
        / "sub-01"
        / "ses-01"
        / "run-01"
    )
    preproc.mkdir(parents=True)
    functional = preproc / "f_downsampled.nii.gz"
    nib.save(
        nib.Nifti1Image(np.ones((2, 2, 2, 7), dtype=np.float32), np.eye(4)),
        functional,
    )
    func = (
        Path(data["outputs"]["bids_dir"])
        / "sub-01"
        / "ses-01"
        / "func"
    )
    func.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    nib.save(
        nib.Nifti1Image(np.zeros((2, 2, 2, 7), dtype=np.float32), np.eye(4)),
        bold,
    )
    bold.with_name("sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
    )

    calls = {}

    class FakeGLMSingle:
        def __init__(self, options):
            calls["options"] = options

        def fit(self, designs, runs, stimdur, tr, *, outputdir, figuredir):
            for existing in Path(outputdir).iterdir():
                if existing.is_file():
                    existing.unlink()
            calls["design_shapes"] = [item.shape for item in designs]
            calls["data_shapes"] = [item.shape for item in runs]
            calls["stimdur"] = stimdur
            calls["tr"] = tr
            Path(figuredir).mkdir(parents=True, exist_ok=True)
            np.save(
                Path(outputdir) / "TYPED_FITHRF_GLMDENOISE_RR.npy",
                {
                    "betasmd": np.zeros((2, 2, 2, 2), dtype=np.float32),
                    "meanvol": np.ones((2, 2, 2), dtype=np.float32),
                },
            )

    package = types.ModuleType("glmsingle")
    module = types.ModuleType("glmsingle.glmsingle")
    module.GLM_single = FakeGLMSingle
    monkeypatch.setitem(sys.modules, "glmsingle", package)
    monkeypatch.setitem(sys.modules, "glmsingle.glmsingle", module)

    stale_output = (
        Path(data["outputs"]["glm_dir"])
        / "sub-01"
        / "ses-01"
        / "TYPED_FITHRF_GLMDENOISE_RR.npy"
    )
    stale_output.parent.mkdir(parents=True)
    np.save(
        stale_output,
        {
            "betasmd": np.full((2, 2, 2, 2), 7, dtype=np.float32),
            "meanvol": np.ones((2, 2, 2), dtype=np.float32),
        },
    )

    config = PipelineConfig.from_dict(data)
    outputs = glmsingle(StageContext(config, None, None, "glm-test"))
    assert np.allclose(
        np.load(stale_output, allow_pickle=True).item()["betasmd"], 0
    )

    assert calls["design_shapes"] == [(5, 4)]
    assert calls["data_shapes"] == [(2, 2, 2, 5)]
    assert calls["stimdur"] == 3.0
    assert calls["tr"] == 1.5
    assert calls["options"]["wantfileoutputs"] == [0, 1, 0, 1]
    assert calls["options"]["wantmemoryoutputs"] == [0, 0, 0, 1]
    condition_path = (
        Path(data["outputs"]["glm_dir"])
        / "sub-01"
        / "ses-01"
        / "condition_indices.npy"
    )
    assert np.load(condition_path).tolist() == [0, 1, 2, 3]
    input_qc = json.loads(
        (Path(data["outputs"]["qc_dir"]) / "glm_input_validation.json").read_text()
    )
    execution_qc = json.loads(
        (Path(data["outputs"]["qc_dir"]) / "glm_execution.json").read_text()
    )
    assert input_qc["valid"] is True
    assert execution_qc["valid"] is True
    assert execution_qc["retained_condition_columns"] == 4
    assert execution_qc["trials"] == 2
    assert execution_qc["trials_per_run"] == [2]
    assert execution_qc["beta_shape"] == [2, 2, 2, 2]
    assert execution_qc["recovered_existing_output"] is False
    assert all(path.exists() for path in outputs)


def test_preprocess_func_uses_exact_fixed_slice_timing_file(tmp_path: Path):
    data = minimal_config(tmp_path)
    timing_source = tmp_path / "tcustom_epi.txt"
    timing_source.write_text("0.000000000000000000e+00\n5.000000000000000000e-01\n")
    data["preprocessing"]["slice_timing"] = {
        "mode": "fixed_file",
        "path": str(timing_source),
    }

    bids = Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-01"
    anat = bids / "anat"
    fmap = bids / "fmap"
    func = bids / "func"
    for directory in (anat, fmap, func):
        directory.mkdir(parents=True)
    (anat / "sub-01_ses-01_T1w.nii.gz").write_bytes(b"t1")
    (fmap / "sub-01_ses-01_magnitude1.nii.gz").write_bytes(b"magnitude")
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    bold.write_bytes(b"bold")
    bold.with_name("sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps(
            {
                "RepetitionTime": 1.5,
                "SliceTiming": [0.0, 0.75],
                "EffectiveEchoSpacing": 0.000275003,
                "PhaseEncodingDirection": "j-",
            }
        ),
        encoding="utf-8",
    )

    preproc = (
        Path(data["outputs"]["preproc_dir"])
        / "sub-01"
        / "ses-01"
        / "anat_fieldmap"
    )
    preproc.mkdir(parents=True)
    for name in (
        "T1_brain.nii.gz",
        "T1_wmseg.nii.gz",
        "fmap_mag_brain.nii.gz",
        "fmap_rads.nii.gz",
    ):
        (preproc / name).write_bytes(b"input")

    class StopAtSliceTimer(RuntimeError):
        pass

    class Runner:
        def run(self, command):
            assert command[0] == "slicetimer"
            raise StopAtSliceTimer

    context = StageContext(
        PipelineConfig.from_dict(data), Runner(), None, "fixed-timing-test"
    )
    with pytest.raises(StopAtSliceTimer):
        preprocess_func(context)

    copied = (
        Path(data["outputs"]["preproc_dir"])
        / "sub-01"
        / "ses-01"
        / "run-01"
        / "slice_timing_fraction.txt"
    )
    assert copied.read_bytes() == timing_source.read_bytes()


def test_preprocess_later_session_requires_ses01_shared_registration(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    data["selection"]["sessions"] = ["ses-02"]

    bids = Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-02"
    fmap = bids / "fmap"
    fmap.mkdir(parents=True)
    (fmap / "sub-01_ses-02_magnitude1.nii.gz").write_bytes(b"magnitude")

    anat = Path(data["outputs"]["preproc_dir"]) / "sub-01" / "ses-02" / "anat_fieldmap"
    anat.mkdir(parents=True)
    for name in (
        "T1_brain.nii.gz",
        "T1_wmseg.nii.gz",
        "fmap_mag_brain.nii.gz",
        "fmap_rads.nii.gz",
    ):
        (anat / name).write_bytes(b"input")
    t1 = bids / "anat" / "sub-01_ses-02_T1w.nii.gz"
    t1.parent.mkdir()
    t1.write_bytes(b"t1")

    with pytest.raises(
        FileNotFoundError,
        match="subject-level registration generated by ses-01/run-01",
    ):
        preprocess_func(
            StageContext(PipelineConfig.from_dict(data), None, None, "later-session")
        )


def test_volume_to_surface_overwrite_rebuilds_all_outputs_and_masks(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    preproc_subject = Path(data["outputs"]["preproc_dir"]) / "sub-01"
    run = preproc_subject / "ses-01" / "run-01"
    run.mkdir(parents=True)
    reference = run / "f_downsampled.nii.gz"
    one_volume = run / "f_skip_stc_mc_fm_1vol.nii.gz"
    nib.save(
        nib.Nifti1Image(np.ones((2, 2, 2, 7), dtype=np.float32), np.eye(4)),
        reference,
    )
    nib.save(
        nib.Nifti1Image(np.ones((2, 2, 2, 1), dtype=np.float32), np.eye(4)),
        one_volume,
    )
    registration = preproc_subject / "reg_output"
    registration.mkdir()
    for name in ("register.dof6.dat", "register.downsampledfunc.dof6.dat"):
        (registration / name).write_text("registration", encoding="utf-8")

    glm = (
        Path(data["outputs"]["glm_dir"])
        / "sub-01"
        / "ses-01"
        / "TYPED_FITHRF_GLMDENOISE_RR.npy"
    )
    glm.parent.mkdir(parents=True)
    np.save(
        glm,
        {"betasmd": np.ones((2, 2, 2, 6), dtype=np.float32)},
    )

    glm_name = "betas_fithrf_GLMdenoise_RR"
    surface_subject = Path(data["outputs"]["surface_dir"]) / "sub-01"
    beta = surface_subject / "beta" / glm_name / "beta01.nii.gz"
    native_root = surface_subject / "nativesurface" / glm_name
    standard_root = surface_subject / "fsaverage5" / glm_name
    roi_root = preproc_subject / "ROIs"
    for directory in (beta.parent, native_root, standard_root, roi_root):
        directory.mkdir(parents=True, exist_ok=True)
    nib.save(
        nib.Nifti1Image(np.zeros((2, 2, 2, 6), dtype=np.float32), np.eye(4)),
        beta,
    )
    for hemi in ("lh", "rh"):
        nib.save(
            nib.Nifti1Image(np.zeros((4, 1, 1, 1), dtype=np.float32), np.eye(4)),
            roi_root / f"brain_mask.self.{hemi}.nii.gz",
        )
        for path in (
            native_root / f"{hemi}.betas_session01.nii.gz",
            standard_root / f"{hemi}.betas_session01.fs5.nii.gz",
            standard_root / f"{hemi}.betas_session01.fs5.sm.nii.gz",
        ):
            nib.save(
                nib.Nifti1Image(
                    np.zeros((4, 1, 1, 6), dtype=np.float32), np.eye(4)
                ),
                path,
            )

    class FakeRunner:
        def __init__(self):
            self.calls = []

        def run(self, command):
            command = [str(item) for item in command]
            self.calls.append(command)
            if command[0] == "mri_binarize":
                return None
            output_flag = "--tval" if "--tval" in command else "--o"
            output = Path(command[command.index(output_flag) + 1])
            trials = 1 if "brain_mask.self" in output.name else 6
            nib.save(
                nib.Nifti1Image(
                    np.ones((4, 1, 1, trials), dtype=np.float32), np.eye(4)
                ),
                output,
            )
            return None

    runner = FakeRunner()
    config = PipelineConfig.from_dict(data)
    context = StageContext(
        config,
        runner,
        None,
        "surface-test",
        current_stage="volume_to_surface",
        rebuild_stage="volume_to_surface",
    )
    outputs = volume_to_surface(context)

    commands = [command[0] for command in runner.calls]
    assert commands.count("mri_vol2surf") == 4
    assert commands.count("mri_binarize") == 2
    assert commands.count("mri_surf2surf") == 2
    assert commands.count("mris_fwhm") == 2
    assert roi_root / "brain_mask.self.lh.nii.gz" in outputs
    assert roi_root / "brain_mask.self.rh.nii.gz" in outputs
    assert np.allclose(nib.load(beta).get_fdata(), 1)
    for hemi in ("lh", "rh"):
        smooth = standard_root / f"{hemi}.betas_session01.fs5.sm.nii.gz"
        assert np.allclose(nib.load(smooth).get_fdata(), 1)


def test_mask_betas_preserves_legacy_full_output_layout(tmp_path: Path):
    data = minimal_config(tmp_path)
    data["selection"]["runs"] = ["01", "02"]
    data["glm"]["design"]["selected_run_indices"] = [0, 1]
    data["beta_extraction"] = {
        "stimuli_per_run": 3,
        "remove_every_n": 3,
        "start_stim_idx": 10,
    }

    mask_root = tmp_path / "masks"
    mask_root.mkdir()
    data["surface"]["mask"] = str(mask_root / "{hemi}.mgz")
    for hemi, values in (("lh", [1, 0, 1, 0]), ("rh", [0, 1, 1, 0])):
        nib.save(
            nib.MGHImage(np.asarray(values, dtype=np.float32)[:, None, None], np.eye(4)),
            mask_root / f"{hemi}.mgz",
        )

    surface = (
        Path(data["outputs"]["surface_dir"])
        / "sub-01"
        / "fsaverage5"
        / "betas_fithrf_GLMdenoise_RR"
    )
    surface.mkdir(parents=True)
    for offset, hemi in enumerate(("lh", "rh")):
        values = np.arange(24, dtype=np.float32).reshape(4, 6) + offset * 100
        nib.save(
            nib.Nifti1Image(values[:, None, None, :], np.eye(4)),
            surface / f"{hemi}.betas_session01.fs5.sm.nii.gz",
        )

    config = PipelineConfig.from_dict(data)
    beta_path, metadata_path = mask_betas(StageContext(config, None, None, "run"))
    expected = Path(data["outputs"]["masked_beta_dir"]) / "full" / "sub-01" / "fsaverage5"
    assert beta_path == expected / "session01_betas.npy"
    assert metadata_path == expected / "session01_metadata.npy"
    assert np.load(beta_path).shape == (4, 4)
    metadata = np.load(metadata_path, allow_pickle=True).item()
    assert metadata["session"] == "01"
    assert metadata["num_stimuli"] == 4
    assert metadata["start_stim_idx"] == 10
    assert metadata["end_stim_idx"] == 13
    assert metadata["data_shape"] == (4, 4)
