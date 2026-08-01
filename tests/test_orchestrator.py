import copy
import json
from pathlib import Path
from types import SimpleNamespace

import nibabel as nib
import numpy as np
import pytest

from fmri_pipeline.cli import (
    _config_with_auto_runs,
    _parse_glm_session_labels,
    _run_glm_sessions,
    _validate_auto_runs_request,
    build_parser,
)
from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.orchestrator import (
    STAGES,
    dry_run,
    runtime_environment,
    selected_stages,
    _file_fingerprint,
    _stage_input_fingerprint,
    _toolchain_fingerprint,
    tool_environment,
)

from fmri_pipeline.stages import StageContext
from fmri_pipeline.stages import STAGE_CONFIG_SECTIONS, generate_config
from test_config import minimal_config


def test_dry_run_is_ordered_and_target_includes_dependencies(tmp_path: Path):
    config = PipelineConfig.from_dict(minimal_config(tmp_path))
    plan = dry_run(config, "validate_design")
    names = [item["stage"] for item in plan]
    assert names == STAGES[: STAGES.index("validate_design") + 1]
    assert selected_stages("all") == STAGES
    assert selected_stages("glmsingle", "validate_design") == [
        "validate_design",
        "project_func_surface",
        "glmsingle",
    ]


def test_start_stage_must_not_follow_target():
    with pytest.raises(ValueError, match="occurs after target"):
        selected_stages("validate_design", "glmsingle")


def test_runtime_prefers_pinned_dcm2niix(tmp_path: Path):
    config = PipelineConfig.from_dict(minimal_config(tmp_path))
    environment = runtime_environment(config)
    assert environment["PATH"].startswith(
        "/usr/local/fsl/fslpython/envs/fslpython/bin:"
    )


def test_runtime_uses_configured_tool_roots_not_current_tool_environment(
    tmp_path: Path, monkeypatch
):
    data = minimal_config(tmp_path)
    data["execution"]["fsl_dir"] = str(tmp_path / "configured-fsl")
    data["execution"]["freesurfer_home"] = str(tmp_path / "configured-freesurfer")
    data["freesurfer"]["subjects_dir"] = str(tmp_path / "configured-subjects")
    monkeypatch.setenv("FSLDIR", str(tmp_path / "ambient-fsl"))
    monkeypatch.setenv("FREESURFER_HOME", str(tmp_path / "ambient-freesurfer"))
    monkeypatch.setenv("SUBJECTS_DIR", str(tmp_path / "ambient-subjects"))
    environment = runtime_environment(PipelineConfig.from_dict(data))
    assert environment["FSLDIR"] == str(tmp_path / "configured-fsl")
    assert environment["FREESURFER_HOME"] == str(tmp_path / "configured-freesurfer")
    assert environment["SUBJECTS_DIR"] == str(tmp_path / "configured-subjects")
    expected_prefix = str(tmp_path / "configured-fsl" / "fslpython/envs/fslpython/bin")
    assert environment["PATH"].startswith(expected_prefix + ":")


def test_cli_defaults_stop_before_glm():
    parser = build_parser()
    run_args = parser.parse_args(["run", "--config", "pipeline.yaml"])
    resume_args = parser.parse_args(["resume", "--config", "pipeline.yaml"])
    assert run_args.stage == "validate_design"
    assert resume_args.stage == "validate_design"
    assert resume_args.handler.__name__ == "_resume"
    glm_args = parser.parse_args(
        [
            "run",
            "--config",
            "pipeline.yaml",
            "--from-stage",
            "validate_design",
            "--stage",
            "glmsingle",
            "--auto-runs",
        ]
    )
    assert glm_args.from_stage == "validate_design"
    assert glm_args.auto_runs is True
    full_args = parser.parse_args(
        [
            "run",
            "--config",
            "pipeline.yaml",
            "--from-stage",
            "validate_design",
            "--stage",
            "mask_betas",
            "--auto-runs",
        ]
    )
    _validate_auto_runs_request(full_args)
    multi_args = parser.parse_args(
        [
            "run-glm-sessions",
            "--batch",
            "batch.yaml",
            "--subject",
            "sub-03",
            "--sessions",
            "07,09,10",
            "--force",
            "qc_report",
        ]
    )
    assert multi_args.handler is _run_glm_sessions
    assert multi_args.force == "qc_report"


def test_resume_help_explains_inclusive_reusable_start_stage(capsys):
    parser = build_parser()
    with pytest.raises(SystemExit):
        parser.parse_args(["resume", "--help"])
    help_text = capsys.readouterr().out
    normalized_help = " ".join(help_text.split())
    assert "included stage" in help_text
    assert "does not mean after the stage" in normalized_help
    assert "may still be reused unless --force is specified" in normalized_help


def test_glm_session_parser_matches_legacy_comma_separated_input():
    assert _parse_glm_session_labels("07,09,10,14,22,23,29,36,41") == [
        "ses-07",
        "ses-09",
        "ses-10",
        "ses-14",
        "ses-22",
        "ses-23",
        "ses-29",
        "ses-36",
        "ses-41",
    ]


def test_run_glm_sessions_orders_sessions_and_accumulates_offsets(
    tmp_path: Path, monkeypatch
):
    session_items = []
    for index, session in enumerate(("ses-01", "ses-02"), start=1):
        root = tmp_path / session
        data = minimal_config(root)
        data["selection"]["sessions"] = [session]
        data["selection"]["runs"] = ["01", "02"]
        data["glm"]["design"]["selected_run_indices"] = [0, 1]
        data["beta_extraction"] = {
            "stimuli_per_run": 3,
            "remove_every_n": 3,
            "start_stim_idx": 0,
        }
        config_path = root / "pipeline.yaml"
        PipelineConfig.from_dict(data).save(config_path)
        session_items.append(
            {
                "session": session,
                "acquisition_time": f"2025010{index}120000000000",
                "config": str(config_path),
                "has_t1": index == 1,
                "anatomy_source_session": "ses-01",
                "runs": ["01", "02"],
            }
        )
    batch = tmp_path / "batch.yaml"
    batch.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "subject": "sub-01",
                "anatomy_session": "ses-01",
                "review": {
                    "session_order": "confirmed",
                    "confirmed_by": "reviewer",
                },
                "sessions": session_items,
            }
        ),
        encoding="utf-8",
    )

    preflight = []

    def resolve_auto_runs(config):
        session = config.data["selection"]["sessions"][0]
        preflight.append(session)
        return config

    monkeypatch.setattr(
        "fmri_pipeline.cli._config_with_auto_runs", resolve_auto_runs
    )
    captured = []
    fail_first = False

    class FakeOrchestrator:
        def __init__(self, config):
            self.config = config
            captured.append(config)

        def run(self, **kwargs):
            assert kwargs["target_stage"] == "qc_report"
            assert kwargs["start_stage"] == "validate_design"
            snapshot = (
                Path(self.config.data["outputs"]["qc_dir"])
                / f"resolved_pipeline.{kwargs['run_id']}.yaml"
            )
            self.config.save(snapshot)
            if fail_first and self.config.data["selection"]["sessions"][0] == "ses-01":
                raise RuntimeError("synthetic first-session failure")
            return kwargs["run_id"]

        def close(self):
            return None

    monkeypatch.setattr("fmri_pipeline.cli.Orchestrator", FakeOrchestrator)
    result = _run_glm_sessions(
        SimpleNamespace(
            batch=str(batch),
            subject="sub-01",
            sessions="02,01",
            force=None,
            continue_on_error=False,
        )
    )

    assert result == 0
    assert [config.data["selection"]["sessions"][0] for config in captured] == [
        "ses-01",
        "ses-02",
    ]
    assert [
        config.data["beta_extraction"]["start_stim_idx"] for config in captured
    ] == [0, 4]
    report = json.loads((tmp_path / "batch_glm_sessions.json").read_text())
    assert report["target_stage"] == "qc_report"
    assert [item["start_stim_idx"] for item in report["offset_plan"]] == [0, 4]
    assert report["results"][0]["end_stim_idx"] == 3
    assert report["results"][1]["start_stim_idx"] == 4
    assert report["results"][1]["end_stim_idx"] == 7

    captured.clear()
    preflight.clear()
    result = _run_glm_sessions(
        SimpleNamespace(
            batch=str(batch),
            subject="sub-01",
            sessions="02",
            force=None,
            continue_on_error=False,
        )
    )
    assert result == 0
    assert len(captured) == 1
    assert preflight == ["ses-01", "ses-02"]
    assert captured[0].data["selection"]["sessions"][0] == "ses-02"
    assert captured[0].data["beta_extraction"]["start_stim_idx"] == 4
    report = json.loads((tmp_path / "batch_glm_sessions.json").read_text())
    assert report["results"][0]["start_stim_idx"] == 4
    snapshot = PipelineConfig.from_file(
        tmp_path
        / "ses-02/work/qc/resolved_pipeline.sub-01-ses-02-glm.yaml"
    )
    assert snapshot.data["beta_extraction"]["start_stim_idx"] == 4

    captured.clear()
    fail_first = True
    result = _run_glm_sessions(
        SimpleNamespace(
            batch=str(batch),
            subject="sub-01",
            sessions="01,02",
            force=None,
            continue_on_error=True,
        )
    )
    assert result == 2
    assert [
        config.data["beta_extraction"]["start_stim_idx"] for config in captured
    ] == [0, 4]
    report = json.loads((tmp_path / "batch_glm_sessions.json").read_text())
    assert [item["status"] for item in report["results"]] == ["failed", "completed"]
    assert report["results"][1]["start_stim_idx"] == 4

    captured.clear()

    def fail_prefix_preflight(config):
        session = config.data["selection"]["sessions"][0]
        if session == "ses-01":
            raise FileNotFoundError("ses-01 design is missing")
        return config

    monkeypatch.setattr(
        "fmri_pipeline.cli._config_with_auto_runs", fail_prefix_preflight
    )
    with pytest.raises(FileNotFoundError, match="ses-01 design is missing"):
        _run_glm_sessions(
            SimpleNamespace(
                batch=str(batch),
                subject="sub-01",
                sessions="02",
                force=None,
                continue_on_error=False,
            )
        )
    assert captured == []


def test_cli_exposes_batch_and_pending_design_workflow():
    parser = build_parser()
    plan = parser.parse_args(
        [
            "plan",
            "--data",
            "dicom",
            "--workdir",
            "work",
            "--subject",
            "sub-05",
            "--session",
            "ses-01",
            "--slice-timing-file",
            "tcustom_epi.txt",
        ]
    )
    batch = parser.parse_args(
        [
            "plan-batch",
            "--data-root",
            "raw",
            "--workdir",
            "work",
            "--subject",
            "sub-05",
            "--slice-timing-file",
            "tcustom_epi.txt",
        ]
    )
    confirm = parser.parse_args(
        ["confirm-batch", "--batch", "batch.yaml", "--reviewer", "Reviewer"]
    )
    attach = parser.parse_args(
        ["attach-design", "--batch", "batch.yaml", "--design-root", "design"]
    )
    batch_run = parser.parse_args(
        [
            "run-batch",
            "--batch",
            "batch.yaml",
            "--stage",
            "preprocess_func",
            "--force",
            "bids_validate",
        ]
    )
    validate = parser.parse_args(
        ["validate", "--config", "pipeline.yaml", "--stage", "preprocess_func",]
    )
    assert plan.design is None
    assert plan.slice_timing_file == "tcustom_epi.txt"
    assert batch.design_root is None and batch.runs is None
    assert batch.slice_timing_file == "tcustom_epi.txt"
    assert confirm.handler.__name__ == "_confirm_batch"
    assert attach.handler.__name__ == "_attach_design"
    assert batch_run.stage == "preprocess_func"
    assert batch_run.force == "bids_validate"
    assert validate.stage == "preprocess_func"


def test_stage_context_rebuild_and_force_enable_overwrite(tmp_path: Path):
    config = PipelineConfig.from_dict(minimal_config(tmp_path))
    context = StageContext(config, None, None, "run")
    assert not context.overwrite
    context.current_stage = "anat_fieldmap"
    assert not context.overwrite
    context.rebuild_stage = "anat_fieldmap"
    assert context.overwrite
    context.rebuild_stage = None
    context.force_stage = "anat_fieldmap"
    assert context.overwrite


def test_generate_config_tracks_a_stable_marker_not_mutable_config(tmp_path: Path):
    config_path = tmp_path / "pipeline.yaml"
    PipelineConfig.from_dict(minimal_config(tmp_path)).save(config_path)
    config = PipelineConfig.from_file(config_path)
    outputs = generate_config(StageContext(config, None, None, "run"))
    assert outputs == [Path(config.data["outputs"]["qc_dir"]) / "config_available.json"]
    assert config_path not in outputs


def test_attaching_design_does_not_invalidate_preprocessing_signatures(tmp_path: Path):
    pending = minimal_config(tmp_path)
    pending["glm"]["design"] = {
        "provider": "pending",
        "path": None,
        "selected_run_indices": [0],
    }
    pending["glm"]["drop_last_trs"] = None
    pending["review"]["parameters"] = {
        "/glm/design": {"source": "pending", "status": "missing"},
        "/glm/drop_last_trs": {"source": "pending", "status": "missing"},
    }
    attached = copy.deepcopy(pending)
    attached["glm"]["design"] = {
        "provider": "external_npy",
        "path": str(tmp_path / "design.npy"),
        "selected_run_indices": [0],
    }
    attached["glm"]["drop_last_trs"] = 2
    attached["review"]["parameters"] = {
        "/glm/design": {"source": "attach_design", "status": "auto_verified"},
        "/glm/drop_last_trs": {
            "source": "dicom_volume_count_minus_design_rows",
            "status": "auto_verified",
        },
    }
    before = PipelineConfig.from_dict(pending)
    after = PipelineConfig.from_dict(attached)
    preprocessing_stages = STAGES[: STAGES.index("preprocess_func") + 1]
    for stage in preprocessing_stages:
        sections = STAGE_CONFIG_SECTIONS[stage]
        assert before.signature(sections) == after.signature(sections), stage


def test_external_file_fingerprint_tracks_contents(tmp_path: Path):
    path = tmp_path / "design.npy"
    path.write_bytes(b"first")
    first = _file_fingerprint(path)
    path.write_bytes(b"second")
    assert _file_fingerprint(path) != first


def test_preprocess_fingerprint_tracks_fixed_slice_timing_contents(tmp_path: Path):
    data = minimal_config(tmp_path)
    timing = tmp_path / "tcustom_epi.txt"
    timing.write_text("0.0\n0.5\n", encoding="utf-8")
    data["preprocessing"]["slice_timing"] = {
        "mode": "fixed_file",
        "path": str(timing),
    }
    config = PipelineConfig.from_dict(data)
    first = _stage_input_fingerprint(config, "preprocess_func")
    timing.write_text("0.0\n0.4\n", encoding="utf-8")
    assert _stage_input_fingerprint(config, "preprocess_func") != first


def test_downstream_fingerprints_track_glm_and_surface_inputs(tmp_path: Path):
    data = minimal_config(tmp_path)
    config = PipelineConfig.from_dict(data)

    glm = (
        Path(data["outputs"]["glm_dir"])
        / "sub-01"
        / "ses-01"
        / "TYPED_FITHRF_GLMDENOISE_RR.npy"
    )
    glm.parent.mkdir(parents=True)
    glm.write_bytes(b"first-glm")
    first_volume = _stage_input_fingerprint(config, "volume_to_surface")
    glm.write_bytes(b"second-glm")
    assert _stage_input_fingerprint(config, "volume_to_surface") != first_volume

    surface = (
        Path(data["outputs"]["surface_dir"])
        / "sub-01"
        / "fsaverage5"
        / "betas_fithrf_GLMdenoise_RR"
        / "lh.betas_session01.fs5.sm.nii.gz"
    )
    surface.parent.mkdir(parents=True)
    surface.write_bytes(b"first-surface")
    first_mask = _stage_input_fingerprint(config, "mask_betas")
    surface.write_bytes(b"second-surface")
    assert _stage_input_fingerprint(config, "mask_betas") != first_mask


def test_volume_first_typeb_mask_fingerprint_tracks_fallback_surface(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    glm = (
        Path(data["outputs"]["glm_dir"])
        / "sub-01"
        / "ses-01"
        / "TYPEB_FITHRF.npy"
    )
    glm.parent.mkdir(parents=True)
    glm.write_bytes(b"typeb")
    surface = (
        Path(data["outputs"]["surface_dir"])
        / "sub-01"
        / "fsaverage5"
        / "betas_fithrf"
        / "lh.betas_session01.fs5.sm.nii.gz"
    )
    surface.parent.mkdir(parents=True)
    surface.write_bytes(b"first-typeb-surface")
    config = PipelineConfig.from_dict(data)
    first = _stage_input_fingerprint(config, "mask_betas")
    surface.write_bytes(b"second-typeb-surface")
    assert _stage_input_fingerprint(config, "mask_betas") != first

def test_surface_first_fingerprints_track_projected_bold_and_hemisphere_glm(

    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
    config = PipelineConfig.from_dict(data)
    projected = (
        Path(data["outputs"]["surface_dir"])
        / "functional"
        / "sub-01"
        / "ses-01"
        / "run-01"
        / "lh.func.fs5.nii.gz"
    )
    projected.parent.mkdir(parents=True)
    projected.write_bytes(b"first-projected")
    first_glm = _stage_input_fingerprint(config, "glmsingle")
    projected.write_bytes(b"second-projected")
    assert _stage_input_fingerprint(config, "glmsingle") != first_glm

    typed = (
        Path(data["outputs"]["glm_dir"])
        / "GLMsingle_outputs_lhfs5"
        / "full"
        / "sub-01"
        / "func1pt8mm"
        / "ses-01"
        / "TYPED_FITHRF_GLMDENOISE_RR.npy"
    )
    typed.parent.mkdir(parents=True)
    typed.write_bytes(b"first-surface-glm")
    first_finalize = _stage_input_fingerprint(config, "volume_to_surface")
    typed.write_bytes(b"second-surface-glm")
    assert _stage_input_fingerprint(config, "volume_to_surface") != first_finalize


def test_plan_and_runtime_share_pinned_tool_path(tmp_path: Path, monkeypatch):
    for name in ("FSLDIR", "FREESURFER_HOME", "SUBJECTS_DIR"):
        monkeypatch.delenv(name, raising=False)

    config = PipelineConfig.from_dict(minimal_config(tmp_path))
    expected = "/usr/local/fsl/fslpython/envs/fslpython/bin:"
    assert tool_environment()["PATH"].startswith(expected)
    assert runtime_environment(config)["PATH"].startswith(expected)


def test_toolchain_fingerprint_tracks_configured_converter(tmp_path: Path):
    data = minimal_config(tmp_path)
    converter = tmp_path / "dcm2bids"
    converter.write_bytes(b"first")
    data["conversion"]["command"] = str(converter)
    config = PipelineConfig.from_dict(data)
    first = _toolchain_fingerprint(config, "convert_bids")
    converter.write_bytes(b"second-version")
    assert _toolchain_fingerprint(config, "convert_bids") != first


def test_auto_runs_discovers_completed_preprocessing_and_validates_bids_design(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    data["beta_extraction"]["stimuli_per_run"] = "from_design"
    design = np.zeros((1, 3, 5, 4), dtype=np.float32)
    design[0, 0, 0, 0] = 1
    design[0, 2, 0, 0] = 1
    design_path = tmp_path / "design.npy"
    np.save(design_path, design)
    data["glm"]["design"]["path"] = str(design_path)

    preproc_session = (
        Path(data["outputs"]["preproc_dir"]) / "sub-01" / "ses-01"
    )
    for run in ("01", "03"):
        run_dir = preproc_session / f"run-{run}"
        run_dir.mkdir(parents=True)
        nib.save(
            nib.Nifti1Image(
                np.zeros((2, 2, 2, 7), dtype=np.float32), np.eye(4)
            ),
            run_dir / "f_downsampled.nii.gz",
        )
    (preproc_session / "run-02").mkdir()

    func = (
        Path(data["outputs"]["bids_dir"]) / "sub-01" / "ses-01" / "func"
    )
    func.mkdir(parents=True)
    for run in ("01", "03"):
        stem = f"sub-01_ses-01_task-visual_run-{run}_bold"
        (func / f"{stem}.nii.gz").write_bytes(b"bold")
        (func / f"{stem}.json").write_text(
            json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
        )

    resolved = _config_with_auto_runs(PipelineConfig.from_dict(data))

    assert resolved.data["selection"]["runs"] == ["01", "03"]
    assert resolved.data["glm"]["design"]["selected_run_indices"] == [0, 2]
    assert resolved.data["beta_extraction"]["stimuli_per_run"] == [1, 1]
    report = json.loads(
        (Path(data["outputs"]["qc_dir"]) / "glm_run_selection.json").read_text()
    )
    assert report["valid"] is True
    assert report["runs"] == ["01", "03"]
    assert [item["events"] for item in report["design_alignment"]] == [1, 1]
    assert report["ignored_run_directories"] == [str(preproc_session / "run-02")]
