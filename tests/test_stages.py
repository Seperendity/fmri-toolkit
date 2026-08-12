import json
import sys
import threading
import time
import types
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

import fmri_pipeline.stages as stages_module

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.stages import (
    StageContext,
    anat_fieldmap,
    convert_bids,
    dicom_bids_audit,
    glmsingle,
    mask_betas,
    preprocess_func,
    preprocess_run,
    preprocess_run_epi_output_paths,
    project_func_surface,
    validate_design,
    validate_image_output,
    validate_preprocess_run_phase_outputs,
    volume_to_surface,
)
from test_config import minimal_config


def test_convert_bids_does_not_treat_staged_external_t1_as_completed(
    tmp_path: Path, monkeypatch
):
    data = minimal_config(tmp_path)
    session_dir = (
        Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-01"
    )
    staged_t1 = session_dir / "anat" / "sub-01_ses-01_T1w.nii.gz"
    staged_t1.parent.mkdir(parents=True)
    staged_t1.write_bytes(b"external-t1")
    staged_t1.with_name("sub-01_ses-01_T1w.json").write_text("{}")
    partial_fmap = (
        session_dir / "fmap" / "sub-01_ses-01_magnitude1.nii.gz"
    )
    partial_fmap.parent.mkdir(parents=True)
    partial_fmap.write_bytes(b"partial-fieldmap")
    partial_fmap.with_name("sub-01_ses-01_magnitude1.json").write_text("{}")
    data["dataset"]["additional_sources"] = [
        {
            "kind": "external_t1",
            "selected": True,
            "staged_path": str(staged_t1),
        }
    ]
    converted_bold = (
        session_dir / "func" / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    )

    class FakeRunner:
        def __init__(self):
            self.commands = []

        def run(self, command):
            self.commands.append(command)
            converted_bold.parent.mkdir(parents=True)
            converted_bold.write_bytes(b"converted-bold")
            converted_bold.with_name(
                "sub-01_ses-01_task-visual_run-01_bold.json"
            ).write_text("{}")
            for suffix in ("magnitude1", "magnitude2", "phasediff"):
                image = (
                    session_dir
                    / "fmap"
                    / f"sub-01_ses-01_{suffix}.nii.gz"
                )
                image.parent.mkdir(parents=True, exist_ok=True)
                image.write_bytes(b"converted-fieldmap")
                image.with_name(
                    f"sub-01_ses-01_{suffix}.json"
                ).write_text("{}")

    runner = FakeRunner()
    monkeypatch.setattr(
        stages_module,
        "_finalize_bids",
        lambda _ctx, outputs: sorted(outputs),
    )
    context = StageContext(PipelineConfig.from_dict(data), runner, None, "run")

    outputs = convert_bids(context)
    assert len(runner.commands) == 1
    assert staged_t1 in outputs
    assert converted_bold in outputs

    convert_bids(context)
    assert len(runner.commands) == 1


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


def test_validate_design_rejects_condition_ids_before_writing_events(
    tmp_path: Path, monkeypatch
):
    design_path = tmp_path / "invalid-condition-ids.npy"
    np.save(
        design_path,
        {
            "design": np.zeros((1, 2, 2), dtype=np.uint8),
            "condition_ids": np.asarray(["only-one-id"]),
        },
    )
    data = minimal_config(tmp_path)
    data["glm"]["design"]["path"] = str(design_path)
    context = StageContext(PipelineConfig.from_dict(data), None, None, "run")
    events_called = False

    def unexpected_events(_config):
        nonlocal events_called
        events_called = True
        return []

    monkeypatch.setattr(stages_module, "write_events_files", unexpected_events)

    with pytest.raises(ValueError, match="condition_ids shape"):
        validate_design(context)

    assert not events_called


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
    data["beta_extraction"]["stimuli_per_run"] = 2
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
            Path(outputdir).mkdir(parents=True, exist_ok=True)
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


def test_preprocess_later_session_volume_does_not_require_registration(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    data["selection"]["sessions"] = ["ses-02"]

    bids = Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-02"
    fmap = bids / "fmap"
    fmap.mkdir(parents=True)
    (fmap / "sub-01_ses-02_magnitude1.nii.gz").write_bytes(b"magnitude")
    func = bids / "func"
    func.mkdir()
    bold = func / "sub-01_ses-02_task-visual_run-01_bold.nii.gz"
    bold.write_bytes(b"bold")
    bold.with_name(bold.name[:-7] + ".json").write_text(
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

    class StopAtSliceTimer(RuntimeError):
        pass

    class Runner:
        def run(self, command):
            assert command[0] == "slicetimer"
            raise StopAtSliceTimer

    with pytest.raises(StopAtSliceTimer):
        preprocess_func(
            StageContext(
                PipelineConfig.from_dict(data), Runner(), None, "later-session"
            )
        )


def test_preprocess_func_limits_parallel_runs_and_preserves_commands(tmp_path: Path):
    data = minimal_config(tmp_path)
    data["selection"]["sessions"] = ["ses-02"]
    runs = [f"{index:02d}" for index in range(1, 8)]
    data["selection"]["runs"] = runs
    data["glm"]["design"]["selected_run_indices"] = list(range(len(runs)))
    data["preprocessing"]["max_parallel_runs"] = 6
    data["execution"]["max_cpus"] = 6

    bids = Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-02"
    anat = bids / "anat"
    fmap = bids / "fmap"
    func = bids / "func"
    for directory in (anat, fmap, func):
        directory.mkdir(parents=True)
    (anat / "sub-01_ses-02_T1w.nii.gz").write_bytes(b"t1")
    (fmap / "sub-01_ses-02_magnitude1.nii.gz").write_bytes(b"magnitude")
    for run in runs:
        bold = func / f"sub-01_ses-02_task-visual_run-{run}_bold.nii.gz"
        bold.write_bytes(b"bold")
        bold.with_name(bold.name[:-7] + ".json").write_text(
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

    session_preproc = (
        Path(data["outputs"]["preproc_dir"])
        / "sub-01"
        / "ses-02"
        / "anat_fieldmap"
    )
    session_preproc.mkdir(parents=True)
    for name in (
        "T1_brain.nii.gz",
        "T1_wmseg.nii.gz",
        "fmap_mag_brain.nii.gz",
        "fmap_rads.nii.gz",
    ):
        (session_preproc / name).write_bytes(b"input")

    registration = Path(data["outputs"]["preproc_dir"]) / "sub-01" / "reg_output"
    registration.mkdir(parents=True)
    for name in (
        "register.dof6.dat",
        "init.register.dof6.dat",
        "register.dof6.dat.mincost",
        "register.dof6.dat.param",
        "register.downsampledfunc.dof6.dat",
        "init.register.downsampledfunc.dof6.dat",
        "register.downsampledfunc.dof6.dat.mincost",
        "register.downsampledfunc.dof6.dat.param",
    ):
        (registration / name).write_bytes(b"registration")

    class Runner:
        def __init__(self):
            self.lock = threading.Lock()
            self.release_applywarp = threading.Event()
            self.active_applywarp = 0
            self.max_active_applywarp = 0
            self.calls = []

        @staticmethod
        def _touch(path):
            output = Path(path)
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_bytes(b"output")

        def run(self, command):
            command = [str(value) for value in command]
            run = next(
                token.split("run-")[1][:2]
                for token in command
                if "run-" in token
            )
            with self.lock:
                self.calls.append((run, command[0]))

            if command[0] == "slicetimer":
                self._touch(command[command.index("-o") + 1])
            elif command[0] == "mcflirt":
                output = command[command.index("-out") + 1]
                self._touch(output)
                self._touch(output + ".par")
                self._touch(output + "_mean_reg.nii.gz")
            elif command[0] == "epi_reg":
                prefix = next(
                    item.split("=", 1)[1]
                    for item in command
                    if item.startswith("--out=")
                )
                self._touch(prefix + "_warp.nii.gz")
                self._touch(prefix + "_1vol.nii.gz")
            elif command[0] == "applywarp":
                with self.lock:
                    self.active_applywarp += 1
                    self.max_active_applywarp = max(
                        self.max_active_applywarp, self.active_applywarp
                    )
                    if self.active_applywarp == 6:
                        self.release_applywarp.set()
                assert self.release_applywarp.wait(timeout=2)
                time.sleep(0.01)
                self._touch(command[command.index("-o") + 1])
                with self.lock:
                    self.active_applywarp -= 1
            elif command[0] == "mri_convert":
                self._touch(command[-1])
            else:
                raise AssertionError(f"unexpected command: {command[0]}")

    runner = Runner()
    outputs = preprocess_func(
        StageContext(PipelineConfig.from_dict(data), runner, None, "parallel-preproc")
    )

    assert runner.max_active_applywarp == 6
    expected = ["slicetimer", "mcflirt", "epi_reg", "applywarp", "mri_convert"]
    for run in runs:
        assert [name for label, name in runner.calls if label == run] == expected
    report_path = Path(data["outputs"]["qc_dir"]) / "preprocess_func_execution.json"
    report = json.loads(report_path.read_text())
    assert report["valid"] is True
    assert report["worker_count"] == 6
    assert report["registration_reused"] is True
    assert len(report["runs"]) == 7
    assert report_path in outputs


@pytest.mark.parametrize("timing_mode", ["from_bids", "fixed"])
def test_later_preprocess_phases_preserve_epi_ready_outputs(
    tmp_path: Path, timing_mode: str
):
    data = minimal_config(tmp_path)
    bids_session = (
        Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-01"
    )
    anat = bids_session / "anat"
    fmap = bids_session / "fmap"
    func = bids_session / "func"
    for directory in (anat, fmap, func):
        directory.mkdir(parents=True)
    t1 = anat / "sub-01_ses-01_T1w.nii.gz"
    magnitude = fmap / "sub-01_ses-01_magnitude1.nii.gz"
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    for path in (t1, magnitude, bold):
        path.write_bytes(b"input")
    bold.with_name(bold.name[:-7] + ".json").write_text(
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
    anat_fieldmap = (
        Path(data["outputs"]["preproc_dir"])
        / "sub-01"
        / "ses-01"
        / "anat_fieldmap"
    )
    anat_fieldmap.mkdir(parents=True)
    for name in (
        "T1_brain.nii.gz",
        "T1_wmseg.nii.gz",
        "fmap_mag_brain.nii.gz",
        "fmap_rads.nii.gz",
    ):
        (anat_fieldmap / name).write_bytes(b"input")
    if timing_mode == "fixed":
        fixed = tmp_path / "fixed_slice_timing.txt"
        fixed.write_text("0.0\n0.5\n", encoding="utf-8")
        data["preprocessing"]["slice_timing"] = {
            "mode": "fixed_file",
            "path": str(fixed),
        }

    class Runner:
        def __init__(self):
            self.calls = []

        @staticmethod
        def _write(path):
            output = Path(path)
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_bytes(b"output")

        def run(self, command):
            command = [str(value) for value in command]
            self.calls.append(command[0])
            if command[0] == "slicetimer":
                self._write(command[command.index("-o") + 1])
            elif command[0] == "mcflirt":
                output = command[command.index("-out") + 1]
                self._write(output)
                self._write(output + ".par")
                self._write(output + "_mean_reg.nii.gz")
            elif command[0] == "epi_reg":
                prefix = next(
                    item.split("=", 1)[1]
                    for item in command
                    if item.startswith("--out=")
                )
                self._write(prefix + "_warp.nii.gz")
                self._write(prefix + "_1vol.nii.gz")
            elif command[0] == "applywarp":
                self._write(command[command.index("-o") + 1])
            elif command[0] == "mri_convert":
                self._write(command[-1])
            else:
                raise AssertionError(f"unexpected command: {command[0]}")

    runner = Runner()
    context = StageContext(
        PipelineConfig.from_dict(data), runner, None, "phase-ownership"
    )
    preprocess_run(context, "01", bold, runner=runner, phase="epi_ready")
    epi_outputs = preprocess_run_epi_output_paths(context, "01")
    before = {
        path: (path.stat().st_size, path.stat().st_mtime_ns, path.read_bytes())
        for path in epi_outputs
    }

    time.sleep(0.002)
    preprocess_run(context, "01", bold, runner=runner, phase="applywarp")
    time.sleep(0.002)
    preprocess_run(context, "01", bold, runner=runner, phase="downsample")

    after = {
        path: (path.stat().st_size, path.stat().st_mtime_ns, path.read_bytes())
        for path in epi_outputs
    }
    assert after == before
    assert runner.calls == [
        "slicetimer",
        "mcflirt",
        "epi_reg",
        "applywarp",
        "mri_convert",
    ]


def test_project_func_surface_omits_unused_smoothed_files(tmp_path: Path):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
    preproc_subject = Path(data["outputs"]["preproc_dir"]) / "sub-01"
    run_dir = preproc_subject / "ses-01" / "run-01"
    run_dir.mkdir(parents=True)
    functional = run_dir / "f_downsampled.nii.gz"
    one_volume = run_dir / "f_skip_stc_mc_fm_1vol.nii.gz"
    nib.save(
        nib.Nifti1Image(np.ones((2, 2, 2, 7), dtype=np.float32), np.eye(4)),
        functional,
    )
    nib.save(
        nib.Nifti1Image(np.ones((2, 2, 2, 1), dtype=np.float32), np.eye(4)),
        one_volume,
    )
    registration = preproc_subject / "reg_output"
    registration.mkdir()
    for name in ("register.dof6.dat", "register.downsampledfunc.dof6.dat"):
        (registration / name).write_text("registration", encoding="utf-8")

    class Runner:
        def __init__(self):
            self.calls = []

        def run(self, command):
            command = [str(value) for value in command]
            self.calls.append(command)
            if command[0] == "mri_binarize":
                return
            output_flag = "--tval" if "--tval" in command else "--o"
            output = Path(command[command.index(output_flag) + 1])
            if command[0] == "mri_vol2surf":
                source = Path(command[command.index("--mov") + 1])
            else:
                source = Path(command[command.index("--i") + 1]) if "--i" in command else Path(command[command.index("--sval") + 1])
            timepoints = nib.load(str(source)).shape[-1]
            nib.save(
                nib.Nifti1Image(
                    np.ones((4, 1, 1, timepoints), dtype=np.float32), np.eye(4)
                ),
                output,
            )

    runner = Runner()
    outputs = project_func_surface(
        StageContext(PipelineConfig.from_dict(data), runner, None, "surface-project")
    )

    commands = [command[0] for command in runner.calls]
    assert commands == [
        "mri_vol2surf",
        "mri_binarize",
        "mri_vol2surf",
        "mri_binarize",
        "mri_vol2surf",
        "mri_vol2surf",
        "mri_surf2surf",
        "mri_surf2surf",
    ]
    fs5 = (
        Path(data["outputs"]["surface_dir"])
        / "functional"
        / "sub-01"
        / "ses-01"
        / "run-01"
        / "lh.func.fs5.nii.gz"
    )
    assert fs5 in outputs
    assert nib.load(str(fs5)).shape == (4, 1, 1, 7)
    assert not any(path.name.endswith("fs5_sm.nii.gz") for path in outputs)
    assert not any(command[0] == "mris_fwhm" for command in runner.calls)
    vol_command = next(
        command
        for command in runner.calls
        if command[0] == "mri_vol2surf" and str(functional) in command
    )
    assert vol_command[vol_command.index("--interp") + 1] == "trilin"
    assert vol_command[vol_command.index("--projfrac") + 1] == "0.5"
    assert "--noreshape" in vol_command and "--cortex" in vol_command


def test_surface_first_glmsingle_runs_lh_then_rh_on_unsmoothed_float64(
    tmp_path: Path, monkeypatch
):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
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
    data["beta_extraction"]["stimuli_per_run"] = 2
    surface_run = (
        Path(data["outputs"]["surface_dir"])
        / "functional"
        / "sub-01"
        / "ses-01"
        / "run-01"
    )
    surface_run.mkdir(parents=True)
    for offset, hemi in enumerate(("lh", "rh")):
        nib.save(
            nib.Nifti1Image(
                np.full((4, 1, 1, 7), 1 + offset, dtype=np.float32), np.eye(4)
            ),
            surface_run / f"{hemi}.func.fs5.nii.gz",
        )

    func = Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-01" / "func"
    func.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    nib.save(nib.Nifti1Image(np.zeros((2, 2, 2, 7)), np.eye(4)), bold)
    bold.with_name("sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
    )
    calls = []

    class FakeGLMSingle:
        def __init__(self, options):
            self.options = options

        def fit(self, designs, runs, stimdur, tr, *, outputdir, figuredir):
            calls.append(
                {
                    "outputdir": outputdir,
                    "shapes": [run.shape for run in runs],
                    "dtypes": [run.dtype for run in runs],
                    "means": [float(run.mean()) for run in runs],
                    "options": self.options,
                }
            )
            Path(outputdir).mkdir(parents=True, exist_ok=True)
            np.save(
                Path(outputdir) / "TYPED_FITHRF_GLMDENOISE_RR.npy",
                {
                    "betasmd": np.zeros((4, 1, 1, 2), dtype=np.float32),
                    "meanvol": np.ones((4, 1, 1), dtype=np.float32),
                },
            )

    package = types.ModuleType("glmsingle")
    module = types.ModuleType("glmsingle.glmsingle")
    module.GLM_single = FakeGLMSingle
    monkeypatch.setitem(sys.modules, "glmsingle", package)
    monkeypatch.setitem(sys.modules, "glmsingle.glmsingle", module)

    outputs = glmsingle(
        StageContext(PipelineConfig.from_dict(data), None, None, "surface-glm")
    )

    assert len(calls) == 2
    assert [Path(call["outputdir"]).parents[3].name for call in calls] == [
        "GLMsingle_outputs_lhfs5",
        "GLMsingle_outputs_rhfs5",
    ]
    assert [call["shapes"] for call in calls] == [[(4, 5)], [(4, 5)]]
    assert all(call["dtypes"] == [np.dtype("float64")] for call in calls)
    assert [call["means"] for call in calls] == [[1.0], [2.0]]
    assert all(call["options"]["wantfileoutputs"] == [0, 1, 0, 1] for call in calls)
    assert sum(path.name == "TYPED_FITHRF_GLMDENOISE_RR.npy" for path in outputs) == 2


def test_surface_first_glmsingle_recovers_typeb_when_typed_is_missing(
    tmp_path: Path, monkeypatch
):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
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
    data["beta_extraction"]["stimuli_per_run"] = 2
    surface_run = (
        Path(data["outputs"]["surface_dir"])
        / "functional/sub-01/ses-01/run-01"
    )
    surface_run.mkdir(parents=True)
    for hemi in ("lh", "rh"):
        nib.save(
            nib.Nifti1Image(np.ones((4, 1, 1, 7), dtype=np.float32), np.eye(4)),
            surface_run / f"{hemi}.func.fs5.nii.gz",
        )
        output = (
            Path(data["outputs"]["glm_dir"])
            / f"GLMsingle_outputs_{hemi}fs5/full/sub-01/func1pt8mm/ses-01"
        )
        output.mkdir(parents=True)
        np.save(
            output / "TYPEB_FITHRF.npy",
            {
                "betasmd": np.zeros((4, 1, 1, 2), dtype=np.float32),
                "meanvol": np.ones((4, 1, 1), dtype=np.float32),
            },
        )
        np.save(output / "condition_indices.npy", np.arange(4))

    func = Path(data["outputs"]["bids_dir"]) / "sub-01/ses-01/func"
    func.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    nib.save(nib.Nifti1Image(np.zeros((2, 2, 2, 7)), np.eye(4)), bold)
    bold.with_name("sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
    )

    class UnexpectedGLMSingle:
        def __init__(self, options):
            raise AssertionError("existing Type-B output should be recovered")

    package = types.ModuleType("glmsingle")
    module = types.ModuleType("glmsingle.glmsingle")
    module.GLM_single = UnexpectedGLMSingle
    monkeypatch.setitem(sys.modules, "glmsingle", package)
    monkeypatch.setitem(sys.modules, "glmsingle.glmsingle", module)

    outputs = glmsingle(
        StageContext(PipelineConfig.from_dict(data), None, None, "surface-typeb")
    )

    assert sum(path.name == "TYPEB_FITHRF.npy" for path in outputs) == 2
    for hemi in ("lh", "rh"):
        report = json.loads(
            (Path(data["outputs"]["qc_dir"]) / f"glm_execution_{hemi}.json").read_text()
        )
        assert report["model_source"] == "TYPEB_FITHRF.npy"
        assert report["fallback_to_typeb"] is True
        assert report["recovered_existing_output"] is True


def test_surface_first_finalize_uses_both_typeb_files_if_one_typed_is_missing(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
    surface_run = (
        Path(data["outputs"]["surface_dir"])
        / "functional"
        / "sub-01"
        / "ses-01"
        / "run-01"
    )
    surface_run.mkdir(parents=True)
    for hemi in ("lh", "rh"):
        nib.save(
            nib.Nifti1Image(np.ones((4, 1, 1, 7), dtype=np.float32), np.eye(4)),
            surface_run / f"{hemi}.func.fs5.nii.gz",
        )
    for hemi, value in (("lh", 11.0), ("rh", 22.0)):
        root = (
            Path(data["outputs"]["glm_dir"])
            / f"GLMsingle_outputs_{hemi}fs5"
            / "full"
            / "sub-01"
            / "func1pt8mm"
            / "ses-01"
        )
        root.mkdir(parents=True)
        payload = {
            "betasmd": np.full((4, 1, 1, 6), value, dtype=np.float32),
            "meanvol": np.ones((4, 1, 1), dtype=np.float32),
        }
        payload["betasmd"][-1, ...] = np.nan
        payload["meanvol"][-1, ...] = 0
        np.save(root / "TYPEB_FITHRF.npy", payload)
        if hemi == "lh":
            typed = dict(payload)
            typed["betasmd"] = np.full((4, 1, 1, 6), 99, dtype=np.float32)
            np.save(root / "TYPED_FITHRF_GLMDENOISE_RR.npy", typed)

    class Runner:
        def __init__(self):
            self.calls = []

        def run(self, command):
            command = [str(value) for value in command]
            self.calls.append(command)
            source = Path(command[command.index("--i") + 1])
            output = Path(command[command.index("--o") + 1])
            nib.save(nib.load(str(source)), output)

    runner = Runner()
    outputs = volume_to_surface(
        StageContext(PipelineConfig.from_dict(data), runner, None, "surface-finalize")
    )

    output_root = Path(data["outputs"]["surface_dir"]) / "full" / "sub-01"
    lh = output_root / "lh.betas_session01.fs5.nii.gz"
    rh_sm = output_root / "rh.betas_session01.fs5_sm.nii.gz"
    lh_data = nib.load(str(lh)).get_fdata()
    rh_data = nib.load(str(rh_sm)).get_fdata()
    assert np.allclose(lh_data[:3], 11)
    assert np.allclose(rh_data[:3], 22)
    assert np.isnan(lh_data[-1]).all()
    assert np.isnan(rh_data[-1]).all()
    assert len(runner.calls) == 2
    assert all(call[call.index("--fwhm") + 1] == "4.0" for call in runner.calls)
    assert lh in outputs and rh_sm in outputs
    report = json.loads(
        (Path(data["outputs"]["qc_dir"]) / "surface_validation.json").read_text()
    )
    assert report["model_source"] == "TYPEB_FITHRF.npy"
    assert report["fallback_applied_to_both_hemispheres"] is True
    for hemi_report in report["hemispheres"]:
        assert hemi_report["nonfinite_background_values_preserved"] > 0
        assert hemi_report["nonfinite_values_after_smoothing"] > 0
        assert hemi_report["finite_after_smoothing"] is False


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


@pytest.mark.parametrize(
    ("mode", "use_typeb"),
    [("volume_first", False), ("volume_first", True), ("surface_first", False)],
)
def test_mask_betas_preserves_legacy_full_output_layout(
    tmp_path: Path, mode: str, use_typeb: bool
):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = mode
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

    if mode == "surface_first":
        surface = Path(data["outputs"]["surface_dir"]) / "full" / "sub-01"
        filename = "{hemi}.betas_session01.fs5_sm.nii.gz"
    else:
        glm_model = "betas_fithrf"
        if use_typeb:
            glm_root = Path(data["outputs"]["glm_dir"]) / "sub-01" / "ses-01"
            glm_root.mkdir(parents=True)
            np.save(glm_root / "TYPEB_FITHRF.npy", {"betasmd": np.zeros(1)})
        else:
            glm_model = "betas_fithrf_GLMdenoise_RR"
        surface = (
            Path(data["outputs"]["surface_dir"])
            / "sub-01"
            / "fsaverage5"
            / glm_model
        )
        filename = "{hemi}.betas_session01.fs5.sm.nii.gz"
    surface.mkdir(parents=True)
    for offset, hemi in enumerate(("lh", "rh")):
        values = np.arange(24, dtype=np.float32).reshape(4, 6) + offset * 100
        nib.save(
            nib.Nifti1Image(values[:, None, None, :], np.eye(4)),
            surface / filename.format(hemi=hemi),
        )

    config = PipelineConfig.from_dict(data)
    beta_path, metadata_path = mask_betas(StageContext(config, None, None, "run"))
    expected = Path(data["outputs"]["masked_beta_dir"]) / "full" / "sub-01" / "fsaverage5"
    assert beta_path == expected / "session01_betas.npy"
    assert metadata_path == expected / "session01_metadata.npy"
    beta = np.load(beta_path)
    assert beta.shape == (4, 4)
    assert beta.flags.c_contiguous is True
    metadata = np.load(metadata_path, allow_pickle=True).item()
    assert metadata["session"] == "01"
    assert metadata["num_stimuli"] == 4
    assert metadata["start_stim_idx"] == 10
    assert metadata["end_stim_idx"] == 13
    assert metadata["data_shape"] == (4, 4)
    assert set(metadata) == {
        "session",
        "num_stimuli",
        "start_stim_idx",
        "end_stim_idx",
        "data_shape",
        "num_vertices",
    }
    with metadata_path.open("rb") as handle:
        assert np.lib.format.read_magic(handle) == (1, 0)
        np.lib.format.read_array_header_1_0(handle)
        assert handle.read(2) == b"\x80\x04"


def test_validate_image_output_keeps_compressed_file_open(
    tmp_path: Path, monkeypatch
):
    path = tmp_path / "four_dimensional.nii.gz"
    nib.save(
        nib.Nifti1Image(
            np.ones((3, 3, 3, 4), dtype=np.float32),
            np.eye(4),
        ),
        path,
    )
    original_load = nib.load
    calls = []

    def recording_load(filename, **kwargs):
        calls.append((filename, kwargs))
        return original_load(filename, **kwargs)

    monkeypatch.setattr(stages_module.nib, "load", recording_load)

    result = validate_image_output(path)

    assert result["finite"] is True
    assert calls == [(str(path), {"keep_file_open": True})]


@pytest.mark.parametrize(
    ("phase", "missing_label"),
    [
        ("complete", "preprocess_func"),
        ("epi_ready", "epi_ready"),
        ("applywarp", "applywarp"),
        ("downsample", "downsample"),
    ],
)
def test_phase_validation_checks_outputs_before_loading_bold(
    tmp_path: Path, monkeypatch, phase: str, missing_label: str
):
    config = PipelineConfig.from_dict(minimal_config(tmp_path))
    context = StageContext(config, None, None, "run")

    def unexpected_validation(_path):
        raise AssertionError("BOLD must not be read when phase outputs are absent")

    monkeypatch.setattr(
        stages_module,
        "validate_image_output",
        unexpected_validation,
    )

    with pytest.raises(
        FileNotFoundError,
        match=f"run-01 {missing_label} missing artifacts",
    ):
        validate_preprocess_run_phase_outputs(
            context,
            "01",
            tmp_path / "missing_bold.nii.gz",
            phase,
        )


def test_mask_betas_derives_variable_counts_and_exports_condition_ids(tmp_path: Path):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
    data["selection"]["runs"] = ["01", "02"]
    data["glm"]["design"]["selected_run_indices"] = [0, 1]
    data["beta_extraction"] = {
        "stimuli_per_run": "from_design",
        "remove_every_n": None,
        "start_stim_idx": 7,
    }

    design = np.zeros((2, 4, 3), dtype=np.uint8)
    design[0, 0, 1] = 1
    design[0, 2, 0] = 1
    design[1, 1, 2] = 1
    design_path = tmp_path / "variable-design.npy"
    np.save(
        design_path,
        {
            "design": design,
            "condition_ids": np.asarray(["image-a", "image-b", "image-c"]),
        },
    )
    data["glm"]["design"]["path"] = str(design_path)

    mask_root = tmp_path / "variable-masks"
    mask_root.mkdir()
    data["surface"]["mask"] = str(mask_root / "{hemi}.mgz")
    for hemi in ("lh", "rh"):
        nib.save(
            nib.MGHImage(np.ones((2, 1, 1), dtype=np.float32), np.eye(4)),
            mask_root / f"{hemi}.mgz",
        )

    surface = Path(data["outputs"]["surface_dir"]) / "full" / "sub-01"
    surface.mkdir(parents=True)
    for offset, hemi in enumerate(("lh", "rh")):
        values = np.arange(6, dtype=np.float32).reshape(2, 3) + offset * 10
        nib.save(
            nib.Nifti1Image(values[:, None, None, :], np.eye(4)),
            surface / f"{hemi}.betas_session01.fs5_sm.nii.gz",
        )

    config = PipelineConfig.from_dict(data)
    outputs = mask_betas(StageContext(config, None, None, "variable-run"))

    assert len(outputs) == 3
    beta_path, metadata_path, condition_ids_path = outputs
    assert np.load(beta_path).shape == (4, 3)
    assert np.load(condition_ids_path).tolist() == [
        "image-b",
        "image-a",
        "image-c",
    ]
    metadata = np.load(metadata_path, allow_pickle=True).item()
    assert metadata["num_stimuli"] == 3
    assert metadata["start_stim_idx"] == 7
    assert metadata["end_stim_idx"] == 9
