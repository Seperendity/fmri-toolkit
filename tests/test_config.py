from pathlib import Path

import pytest

from fmri_pipeline.config import ConfigError, PipelineConfig


def minimal_config(tmp_path: Path):
    work = tmp_path / "work"
    return {
        "schema_version": 1,
        "dataset": {
            "id": "test",
            "input_type": "dicom",
            "root": str(tmp_path),
            "additional_sources": [],
        },
        "outputs": {
            "workdir": str(work),
            "bids_dir": str(work / "bids"),
            "preproc_dir": str(work / "preproc"),
            "glm_dir": str(work / "glm"),
            "surface_dir": str(work / "surface"),
            "masked_beta_dir": str(work / "masked"),
            "qc_dir": str(work / "qc"),
            "logs_dir": str(work / "logs"),
            "state_db": str(work / "state.sqlite"),
        },
        "selection": {
            "subjects": ["sub-01"],
            "sessions": ["ses-01"],
            "tasks": ["visual"],
            "runs": ["01"],
            "exclude": [],
        },
        "conversion": {
            "enabled": True,
            "overwrite": False,
            "command": "dcm2bids",
            "dcm2bids_config": str(work / "dcm.json"),
            "series_rules": [],
        },
        "anatomical": {
            "t1_selector": {"strategy": "same_session_first_valid"},
            "bet_fraction": 0.5,
            "wm_threshold": 0.5,
            "gm_threshold": 0.4,
        },
        "preprocessing": {
            "slice_timing": {"mode": "from_bids"},
            "dummy_scans": 0,
            "distortion_correction": "siemens_phasediff",
            "fieldmap_delta_te_ms": 2.46,
            "output_voxel_size": [2, 2, 2],
        },
        "glm": {
            "mode": "volume_first",
            "design": {
                "path": "/design.npy",
                "selected_run_indices": [0],
                "drop_inactive_conditions": False,
            },
            "stimdur": 3.0,
            "drop_last_trs": 2,
            "options": {
                "wantlibrary": True,
                "wantglmdenoise": True,
                "wantfracridge": True,
            },
        },
        "freesurfer": {
            "mode": "existing",
            "subjects_dir": "/subjects",
            "subject_mapping": {"sub-01": "sub01"},
        },
        "surface": {
            "space": "fsaverage5",
            "smoothing_fwhm": 4.0,
            "mask": "/mask/{hemi}.mgz",
        },
        "beta_extraction": {
            "stimuli_per_run": 105,
            "remove_every_n": 21,
            "start_stim_idx": 0,
        },
        "execution": {
            "runner": "local",
            "max_cpus": 1,
            "max_memory_gb": 8,
            "overwrite": False,
        },
        "overrides": [],
        "review": {"parameters": {}, "notes": [], "candidates": []},
    }


def test_execution_tool_paths_default_for_legacy_configs_and_allow_overrides(tmp_path):
    data = minimal_config(tmp_path)
    config = PipelineConfig.from_dict(data)
    assert config.data["execution"]["fsl_dir"] == "/usr/local/fsl"
    assert config.data["execution"]["freesurfer_home"] == "/usr/local/freesurfer"

    data = minimal_config(tmp_path)
    data["execution"]["fsl_dir"] = "/opt/fsl"
    data["execution"]["freesurfer_home"] = "/opt/freesurfer"
    config = PipelineConfig.from_dict(data)
    assert config.data["execution"]["fsl_dir"] == "/opt/fsl"
    assert config.data["execution"]["freesurfer_home"] == "/opt/freesurfer"

    data = minimal_config(tmp_path)
    data["execution"]["fsl_dir"] = ""
    with pytest.raises(ConfigError, match="execution.fsl_dir"):
        PipelineConfig.from_dict(data)


@pytest.mark.parametrize(
    ("mutate", "message"),
    [
        (
            lambda data: data["glm"]["options"].__setitem__(
                "wantglmdenoise", "false"
            ),
            "values must be boolean",
        ),
        (
            lambda data: data["surface"].__setitem__("space", "fsaverage6"),
            "surface.space",
        ),
        (
            lambda data: data["surface"].__setitem__("mask", "/mask/lh.mgz"),
            "surface.mask",
        ),
        (
            lambda data: data["beta_extraction"].__setitem__(
                "remove_every_n", 0
            ),
            "positive integer",
        ),
    ],
)
def test_scientific_parameters_are_strictly_validated(tmp_path, mutate, message):
    data = minimal_config(tmp_path)
    mutate(data)
    with pytest.raises(ConfigError, match=message):
        PipelineConfig.from_dict(data)


def test_stimuli_per_run_accepts_from_design_and_per_run_counts(tmp_path):
    data = minimal_config(tmp_path)
    data["beta_extraction"]["stimuli_per_run"] = "from_design"
    assert (
        PipelineConfig.from_dict(data).data["beta_extraction"]["stimuli_per_run"]
        == "from_design"
    )

    data = minimal_config(tmp_path)
    data["beta_extraction"]["stimuli_per_run"] = [104]
    assert PipelineConfig.from_dict(data).data["beta_extraction"][
        "stimuli_per_run"
    ] == [104]

    data["beta_extraction"]["stimuli_per_run"] = [104, 105]
    with pytest.raises(ConfigError, match="one count per run"):
        PipelineConfig.from_dict(data)

    data["beta_extraction"]["stimuli_per_run"] = [0]
    with pytest.raises(ConfigError, match="positive integers"):
        PipelineConfig.from_dict(data)


def test_preprocessing_parallel_run_defaults_and_cpu_limit(tmp_path):
    data = minimal_config(tmp_path)
    config = PipelineConfig.from_dict(data)
    assert config.data["preprocessing"]["max_parallel_runs"] == 1

    data["preprocessing"]["max_parallel_runs"] = 6
    data["execution"]["max_cpus"] = 6
    config = PipelineConfig.from_dict(data)
    assert config.data["preprocessing"]["max_parallel_runs"] == 6

    data["preprocessing"]["max_parallel_runs"] = 7
    with pytest.raises(ConfigError, match="cannot exceed execution.max_cpus"):
        PipelineConfig.from_dict(data)


def test_preprocessing_parallel_runs_must_be_positive(tmp_path):
    data = minimal_config(tmp_path)
    data["preprocessing"]["max_parallel_runs"] = 0
    with pytest.raises(ConfigError, match="must be a positive integer"):
        PipelineConfig.from_dict(data)


def test_surface_first_is_default_for_configs_without_a_mode(tmp_path):
    data = minimal_config(tmp_path)
    data["glm"].pop("mode")

    config = PipelineConfig.from_dict(data)

    assert config.data["glm"]["mode"] == "surface_first"
    assert config.data["glm"]["hemispheres"] == ["lh", "rh"]
    assert config.data["glm"]["fallback_model"] == "typeb_if_typed_missing"
    assert config.data["surface"]["functional_projection"] == {
        "interpolation": "trilin",
        "projection_fraction": 0.5,
        "cortex_only": True,
        "smooth_before_glm": False,
    }
    assert config.data["surface"]["filename_style"] == "legacy_underscore"


def test_surface_first_historical_parameters_are_strict(tmp_path):
    data = minimal_config(tmp_path)
    data["glm"]["mode"] = "surface_first"
    data["surface"]["functional_projection"] = {
        "interpolation": "nearest",
        "projection_fraction": 0.5,
        "cortex_only": True,
        "smooth_before_glm": False,
    }

    with pytest.raises(ConfigError, match="historical surface-first settings"):
        PipelineConfig.from_dict(data)


def test_inactive_design_columns_cannot_be_dropped_in_legacy_mode(tmp_path):
    data = minimal_config(tmp_path)
    data["glm"]["design"]["drop_inactive_conditions"] = True
    with pytest.raises(ConfigError, match="must be false"):
        PipelineConfig.from_dict(data)


def test_unknown_field_is_rejected(tmp_path):
    data = minimal_config(tmp_path)
    data["glm"]["mystery"] = 1
    with pytest.raises(ConfigError, match="unknown fields in glm"):
        PipelineConfig.from_dict(data)


def test_unresolved_parameter_blocks_run(tmp_path):
    data = minimal_config(tmp_path)
    data["review"]["parameters"]["/glm/stimdur"] = {
        "source": "default",
        "status": "needs_confirmation",
    }
    config = PipelineConfig.from_dict(data)
    with pytest.raises(ConfigError, match="unresolved scientific parameters"):
        config.assert_runnable()


def test_same_specificity_override_conflict_is_rejected(tmp_path):
    data = minimal_config(tmp_path)
    data["overrides"] = [
        {"match": {"subject": "sub-01"}, "set": {"glm": {"stimdur": 2.0}}},
        {"match": {"subject": "sub-01"}, "set": {"glm": {"stimdur": 3.0}}},
    ]
    config = PipelineConfig.from_dict(data)
    with pytest.raises(ConfigError, match="conflicting overrides"):
        config.resolved_for("sub-01", "ses-01", "01")


def test_multi_subject_config_is_rejected(tmp_path):
    data = minimal_config(tmp_path)
    data["selection"]["subjects"] = ["sub-01", "sub-02"]
    with pytest.raises(ConfigError, match="exactly one value"):
        PipelineConfig.from_dict(data)


def test_design_indices_must_match_selected_runs(tmp_path):
    data = minimal_config(tmp_path)
    data["selection"]["runs"] = ["01", "02"]
    data["glm"]["design"]["selected_run_indices"] = [0]
    with pytest.raises(ConfigError, match="one index per"):
        PipelineConfig.from_dict(data)


def test_authors_must_be_a_list(tmp_path):
    data = minimal_config(tmp_path)
    data["dataset"]["authors"] = "Researcher"
    with pytest.raises(ConfigError, match="authors must be a list"):
        PipelineConfig.from_dict(data)


def test_unapplied_overrides_block_execution(tmp_path):
    data = minimal_config(tmp_path)
    data["overrides"] = [
        {"match": {"run": "01"}, "set": {"preprocessing": {"dummy_scans": 1}}}
    ]
    config = PipelineConfig.from_dict(data)
    with pytest.raises(ConfigError, match="not yet applied"):
        config.assert_runnable()


def test_design_indices_must_match_bids_run_entities(tmp_path):
    data = minimal_config(tmp_path)
    data["selection"]["runs"] = ["02"]
    data["glm"]["design"]["selected_run_indices"] = [0]
    with pytest.raises(ConfigError, match="run - 1"):
        PipelineConfig.from_dict(data)


def test_unsupported_selector_and_disabled_conversion_are_rejected(tmp_path):
    data = minimal_config(tmp_path)
    data["anatomical"]["t1_selector"] = {"strategy": "first_valid"}
    with pytest.raises(ConfigError, match="same_session_first_valid"):
        PipelineConfig.from_dict(data)

    data = minimal_config(tmp_path)
    data["conversion"]["enabled"] = False
    with pytest.raises(ConfigError, match="must be true"):
        PipelineConfig.from_dict(data)


def test_unapplied_exclusions_block_execution(tmp_path):
    data = minimal_config(tmp_path)
    data["selection"]["exclude"] = [{"run": "01"}]
    config = PipelineConfig.from_dict(data)
    with pytest.raises(ConfigError, match="selection.exclude is not applied"):
        config.assert_runnable()


def test_runs_must_be_ascending_for_shared_registration(tmp_path):
    data = minimal_config(tmp_path)
    data["selection"]["runs"] = ["02", "01"]
    data["glm"]["design"]["selected_run_indices"] = [1, 0]
    with pytest.raises(ConfigError, match="ascending order"):
        PipelineConfig.from_dict(data)


def test_runnable_config_requires_external_inputs(tmp_path):
    data = minimal_config(tmp_path)
    dcm_config = Path(data["conversion"]["dcm2bids_config"])
    dcm_config.parent.mkdir(parents=True, exist_ok=True)
    dcm_config.write_text("{}", encoding="utf-8")
    data["glm"]["design"]["path"] = str(tmp_path / "missing-design.npy")
    config = PipelineConfig.from_dict(data)
    config.assert_runnable("preprocess_func")
    with pytest.raises(ConfigError, match="glm.design.path does not exist"):
        config.assert_runnable()


def test_native_surface_geometry_can_be_skipped_for_reused_fsaverage_inputs(tmp_path):
    data = minimal_config(tmp_path)
    work = Path(data["outputs"]["workdir"])
    work.mkdir(parents=True)

    design = tmp_path / "design.npy"
    design.write_bytes(b"design")
    data["glm"]["design"]["path"] = str(design)
    dcm_config = work / "dcm.json"
    dcm_config.write_text("{}", encoding="utf-8")

    subjects_dir = tmp_path / "subjects"
    data["freesurfer"]["subjects_dir"] = str(subjects_dir)
    for name in ("fsaverage5",):
        for hemi in ("lh", "rh"):
            for surface_name in ("white", "pial", "sphere.reg"):
                path = subjects_dir / name / "surf" / f"{hemi}.{surface_name}"
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_bytes(b"surface")

    mask_root = tmp_path / "mask"
    data["surface"]["mask"] = str(mask_root / "{hemi}.mgz")
    for hemi in ("lh", "rh"):
        mask = mask_root / f"{hemi}.mgz"
        mask.parent.mkdir(parents=True, exist_ok=True)
        mask.write_bytes(b"mask")

    data["glm"]["mode"] = "surface_first"
    config = PipelineConfig.from_dict(data)
    with pytest.raises(ConfigError, match="required FreeSurfer geometry"):
        config.assert_runnable("mask_betas")
    config.assert_runnable(
        "mask_betas", require_native_surface_geometry=False
    )


def test_informational_series_rules_cannot_silently_override_converter(tmp_path):
    data = minimal_config(tmp_path)
    data["conversion"]["series_rules"] = [{"match": {}, "bids": {}}]
    with pytest.raises(ConfigError, match="dcm2bids_config"):
        PipelineConfig.from_dict(data)


def test_pending_design_allows_preprocessing_but_blocks_design_validation(tmp_path):
    data = minimal_config(tmp_path)
    work = Path(data["outputs"]["workdir"])
    work.mkdir(parents=True)
    Path(data["conversion"]["dcm2bids_config"]).write_text("{}")
    data["glm"]["design"] = {
        "provider": "pending",
        "path": None,
        "selected_run_indices": [0],
    }
    data["glm"]["drop_last_trs"] = None
    data["review"]["parameters"] = {
        "/glm/design": {"source": "pending", "status": "missing"},
        "/glm/drop_last_trs": {"source": "pending", "status": "missing"},
    }
    config = PipelineConfig.from_dict(data)
    config.assert_runnable("preprocess_func")
    with pytest.raises(ConfigError, match="requires a design matrix"):
        config.assert_runnable("validate_design")


def test_fixed_slice_timing_config_is_strict_and_requires_input(tmp_path):
    data = minimal_config(tmp_path)
    timing = tmp_path / "tcustom_epi.txt"
    timing.write_text("0.0\n0.5\n", encoding="utf-8")
    data["preprocessing"]["slice_timing"] = {
        "mode": "fixed_file",
        "path": str(timing),
    }
    PipelineConfig.from_dict(data)

    data["preprocessing"]["slice_timing"]["extra"] = True
    with pytest.raises(ConfigError, match="requires exactly"):
        PipelineConfig.from_dict(data)

    data = minimal_config(tmp_path)
    data["glm"]["design"] = {
        "provider": "pending",
        "path": None,
        "selected_run_indices": [0],
    }
    data["glm"]["drop_last_trs"] = None
    data["preprocessing"]["slice_timing"] = {
        "mode": "fixed_file",
        "path": str(tmp_path / "missing.txt"),
    }
    config = PipelineConfig.from_dict(data)
    with pytest.raises(ConfigError, match="slice_timing.path does not exist"):
        config.assert_runnable("preprocess_func")


def test_shared_session_anatomy_selector_is_accepted(tmp_path):
    data = minimal_config(tmp_path)
    data["anatomical"]["t1_selector"] = {
        "strategy": "shared_session_preprocessed",
        "source_session": "ses-01",
        "t1_path": str(tmp_path / "ses-01_T1w.nii.gz"),
        "preproc_dir": str(tmp_path / "ses-01" / "anat_fieldmap"),
    }
    PipelineConfig.from_dict(data)


def test_qc_judge_section_is_optional_and_validated(tmp_path):
    data = minimal_config(tmp_path)
    # Absent section stays valid.
    PipelineConfig.from_dict(data)

    data["qc_judge"] = {
        "thresholds": {"mean_fd_mm": 0.35},
        "min_anomaly_group_size": 4,
        "anomaly_z_threshold": 3.5,
        "visual": {
            "enabled": True,
            "provider": "DeepSeek",
            "concurrency": 2,
        },
    }
    PipelineConfig.from_dict(data)

    data["qc_judge"]["unknown_key"] = True
    with pytest.raises(ConfigError, match="unknown fields in qc_judge"):
        PipelineConfig.from_dict(data)
    del data["qc_judge"]["unknown_key"]

    data["qc_judge"]["visual"]["provider"] = "nope"
    with pytest.raises(ConfigError, match="provider must be one of"):
        PipelineConfig.from_dict(data)

    data["qc_judge"]["visual"]["provider"] = "vllm"
    data["qc_judge"]["thresholds"] = {"mean_fd_mm": "0.3"}
    with pytest.raises(ConfigError, match="thresholds must map"):
        PipelineConfig.from_dict(data)


@pytest.mark.parametrize("options", [
    {"registration_view": "unknown"}, {"enable_thinking": "false"},
    {"max_tokens": 0}, {"max_tokens": True}, {"max_tokens": 1.5},
    {"provider": "deepseek", "enable_thinking": True},
])
def test_qc_visual_diagnostic_options_reject_invalid_values(tmp_path, options):
    data = minimal_config(tmp_path)
    data["qc_judge"] = {"visual": options}
    with pytest.raises(ConfigError):
        PipelineConfig.from_dict(data)


def test_qc_visual_paired_options_are_accepted(tmp_path):
    data = minimal_config(tmp_path)
    data["qc_judge"] = {"visual": {"registration_view": "paired", "enable_thinking": True, "max_tokens": 8192}}
    PipelineConfig.from_dict(data)
