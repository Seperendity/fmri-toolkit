import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

import glm_beta.glmsingle_cross_session as cross_session
from fmri_pipeline.runtime import SubjectWorkdirLock
from glm_beta.glmsingle_cross_session import (
    SUB04_20260723_PROFILE,
    SUB04_20260723_ACTUAL_ONSETS_PROFILE,
    ExperimentError,
    build_condition_trial_indices,
    experiment_summary,
    load_experiment_design,
    validate_surface_inputs,
)
from glm_beta.glmsingle_cross_session_runner import (
    _initialize_manifest,
    _output_identity,
    _output_lock_path,
    export_masked_betas,
    fit_hemisphere,
    run_experiment,
    smooth_typed_outputs,
)


def _synthetic_experiment(
    tmp_path: Path,
    *,
    repeats=(3, 3),
    excluded_trial_metadata=(),
):
    surface_root = tmp_path / "surface"
    design = np.zeros((3, 5, 2), dtype=np.uint8)
    for condition, count in enumerate(repeats):
        for run_index in range(count):
            design[run_index, 1 + condition * 2, condition] = 1
    condition_ids = np.asarray(["condition-a", "condition-b"], dtype=object)
    run_metadata = []
    trial_metadata = []
    for run_index in range(3):
        session_index = run_index + 1
        run_metadata.append(
            {
                "design_run_index_zero_based": run_index,
                "session_index": session_index,
                "acquired_session": f"session-{session_index:02d}",
                "acquired_run_in_session": 1,
            }
        )
        onset_rows, condition_columns = np.nonzero(design[run_index])
        order = np.argsort(onset_rows, kind="stable")
        for trial_in_run, event_index in enumerate(order, start=1):
            onset = int(onset_rows[event_index])
            condition = int(condition_columns[event_index])
            trial_metadata.append(
                {
                    "design_run_index_zero_based": run_index,
                    "chronological_trial_in_run": trial_in_run,
                    "condition_column": condition,
                    "condition_id": condition_ids[condition],
                    "onset_tr": onset,
                }
            )
        run_root = (
            surface_root / f"ses-{session_index:02d}" / "run-01"
        )
        run_root.mkdir(parents=True)
        for hemi_index, hemisphere in enumerate(("lh", "rh")):
            data = np.full(
                (4, 1, 1, 5),
                session_index + hemi_index,
                dtype=np.float32,
            )
            nib.save(
                nib.Nifti1Image(data, np.eye(4)),
                run_root / f"{hemisphere}.func.fs5.nii.gz",
            )

    xvalscheme = np.empty(3, dtype=object)
    for index in range(3):
        xvalscheme[index] = np.asarray([index], dtype=np.int16)
    payload = {
        "design": design,
        "condition_ids": condition_ids,
        "session_indicator": np.asarray([[1, 2, 3]], dtype=np.int16),
        "xvalscheme": xvalscheme,
        "run_metadata": run_metadata,
        "trial_metadata": trial_metadata,
        "excluded_trial_metadata": list(excluded_trial_metadata),
        "tr": 1.5,
        "stimdur": 3.0,
    }
    design_path = tmp_path / "global_design.npy"
    np.save(design_path, payload)
    experiment = load_experiment_design(
        design_path,
        surface_root,
    )
    return experiment, surface_root


class _FakeGLMSingle:
    options = []

    def __init__(self, options):
        self.options.append(options)
        self.params = options

    def fit(
        self,
        design,
        data,
        stimdur,
        tr,
        outputdir=None,
        figuredir=None,
    ):
        output = Path(outputdir)
        figures = Path(figuredir)
        output.mkdir(parents=True)
        figures.mkdir(parents=True)
        vertices = data[0].shape[0]
        trials = sum(int(run.sum()) for run in design)
        betas = np.arange(vertices * trials, dtype=np.float32).reshape(
            vertices, 1, 1, trials
        )
        np.save(output / "DESIGNINFO.npy", {"params": self.params})
        np.save(
            output / "TYPED_FITHRF_GLMDENOISE_RR.npy",
            {
                "betasmd": betas,
                "meanvol": np.ones((vertices, 1, 1), dtype=np.float32),
                "FRACvalue": np.full(
                    (vertices, 1, 1), 0.5, dtype=np.float32
                ),
                "pcnum": 2,
            },
        )


class _CopySmoothingRunner:
    def __init__(self):
        self.calls = []

    def run(self, command):
        self.calls.append(command)
        source = Path(command[command.index("--i") + 1])
        output = Path(command[command.index("--o") + 1])
        image = nib.load(str(source))
        nib.save(
            nib.Nifti1Image(
                image.get_fdata(dtype=np.float32), image.affine
            ),
            output,
        )


def _write_mask(path: Path, values):
    path.parent.mkdir(parents=True, exist_ok=True)
    data = np.asarray(values, dtype=np.float32).reshape(-1, 1, 1)
    nib.save(nib.MGHImage(data, np.eye(4)), path)


def test_design_mapping_and_surface_validation(tmp_path: Path):
    experiment, _ = _synthetic_experiment(tmp_path)

    assert [spec.session_label for spec in experiment.run_specs] == [
        "ses-01",
        "ses-02",
        "ses-03",
    ]
    assert experiment.condition_trial_indices.tolist() == [
        [0, 2, 4],
        [1, 3, 5],
    ]
    assert experiment.condition_repetitions.tolist() == [3, 3]
    assert [row["start"] for row in experiment.session_offsets] == [0, 2, 4]

    surface = validate_surface_inputs(experiment)
    summary = experiment_summary(experiment, surface)
    assert summary["runs"] == 3
    assert summary["conditions"] == 2
    assert summary["trials"] == 6
    assert summary["surface_files"] == 6
    assert summary["condition_repetitions"] == {
        "min": 3,
        "max": 3,
        "distribution": {"3": 2},
    }
    assert summary["excluded_trials"] == 0


def test_condition_trial_indices_reject_incomplete_repeats():
    design = np.zeros((3, 4, 2), dtype=np.uint8)
    design[:, 0, 0] = 1
    design[:2, 1, 1] = 1

    with pytest.raises(ExperimentError, match="do not have"):
        build_condition_trial_indices(design, expected_repetitions=3)


def test_design_rejects_trial_onset_metadata_drift(tmp_path: Path):
    experiment, surface_root = _synthetic_experiment(tmp_path)
    payload = np.load(experiment.source_path, allow_pickle=True).item()
    payload["trial_metadata"][0]["onset_tr"] = 2
    np.save(experiment.source_path, payload)

    with pytest.raises(ExperimentError, match="onset TR mismatch"):
        load_experiment_design(experiment.source_path, surface_root)


def test_design_rejects_missing_trial_metadata_fields(tmp_path: Path):
    experiment, surface_root = _synthetic_experiment(tmp_path)
    payload = np.load(experiment.source_path, allow_pickle=True).item()
    payload["trial_metadata"][0].pop("condition_id")
    np.save(experiment.source_path, payload)

    with pytest.raises(ExperimentError, match="missing fields.*condition_id"):
        load_experiment_design(experiment.source_path, surface_root)


def test_fixed_profile_is_optional_and_rejects_other_experiments(tmp_path: Path):
    experiment, surface_root = _synthetic_experiment(tmp_path)

    with pytest.raises(ExperimentError, match="fixed sub-04 experiment"):
        load_experiment_design(
            experiment.source_path,
            surface_root,
            profile=SUB04_20260723_PROFILE,
        )

    with pytest.raises(
        ExperimentError, match="actual-onset sub-04 experiment"
    ):
        load_experiment_design(
            experiment.source_path,
            surface_root,
            profile=SUB04_20260723_ACTUAL_ONSETS_PROFILE,
        )


def test_actual_profile_accepts_reviewed_variable_repetitions(
    tmp_path: Path, monkeypatch
):
    excluded = {
        "acquired_session": "session-03",
        "acquired_run_in_session": 1,
        "condition_id": "condition-b",
        "exclusion_reason": "synthetic truncated presentation",
    }
    experiment, surface_root = _synthetic_experiment(
        tmp_path,
        repeats=(3, 2),
        excluded_trial_metadata=[excluded],
    )
    expected = {
        "EXPECTED_RUNS": 3,
        "EXPECTED_TIMEPOINTS": 5,
        "EXPECTED_CONDITIONS": 2,
        "EXPECTED_EVENTS_PER_RUN": 2,
        "EXPECTED_SESSIONS": 3,
        "EXPECTED_SESSION_RUN_COUNTS": [1, 1, 1],
        "SUB04_ACTUAL_ONSETS_TRIALS": 5,
        "SUB04_ACTUAL_ONSETS_SHORT_RUN_INDICES": (2,),
        "SUB04_ACTUAL_ONSETS_SHORT_RUN_EVENTS": 1,
        "SUB04_ACTUAL_ONSETS_REPETITIONS": {2: 1, 3: 1},
        "SUB04_ACTUAL_ONSETS_SESSION_SPANS": {2: 1, 3: 1},
        "SUB04_ACTUAL_ONSETS_EXCLUDED_TRIALS": 1,
    }
    for name, value in expected.items():
        monkeypatch.setattr(cross_session, name, value)

    reviewed = load_experiment_design(
        experiment.source_path,
        surface_root,
        profile=SUB04_20260723_ACTUAL_ONSETS_PROFILE,
    )

    assert reviewed.trials == 5
    assert reviewed.condition_repetitions.tolist() == [3, 2]
    assert reviewed.excluded_trial_metadata == (excluded,)


def test_generic_condition_indices_allow_variable_repetitions():
    design = np.zeros((3, 4, 2), dtype=np.uint8)
    design[:, 0, 0] = 1
    design[:2, 1, 1] = 1

    indices, repetitions = build_condition_trial_indices(design)

    assert indices.tolist() == [[0, 2, 4], [1, 3, -1]]
    assert indices.dtype == np.int64
    assert repetitions.tolist() == [3, 2]


def test_variable_repetitions_export_numeric_indices_and_audit(tmp_path: Path):
    excluded = {
        "acquired_session": "session-03",
        "acquired_run_in_session": 1,
        "condition_id": "condition-b",
        "exclusion_reason": "synthetic truncated presentation",
    }
    experiment, _ = _synthetic_experiment(
        tmp_path,
        repeats=(3, 2),
        excluded_trial_metadata=[excluded],
    )
    output_root = tmp_path / "output"
    smoothed_paths = {}
    for hemi_index, hemisphere in enumerate(("lh", "rh")):
        path = output_root / f"{hemisphere}.smoothed.nii.gz"
        path.parent.mkdir(parents=True, exist_ok=True)
        values = np.arange(20, dtype=np.float32).reshape(4, 1, 1, 5)
        nib.save(nib.Nifti1Image(values + hemi_index * 100, np.eye(4)), path)
        smoothed_paths[hemisphere] = path

    subjects_dir = tmp_path / "subjects"
    _write_mask(
        subjects_dir / "fsaverage5/label/lh.nsdgeneral.mgz",
        [1, 1, 0, 0],
    )
    _write_mask(
        subjects_dir / "fsaverage5/label/rh.nsdgeneral.mgz",
        [0, 0, 1, 1],
    )
    exports = export_masked_betas(
        experiment,
        output_root,
        smoothed_paths,
        subjects_dir=subjects_dir,
        subject="sub-04",
    )

    destination = output_root / "masked_betas/full/sub-04/fsaverage5"
    global_betas = np.load(destination / "global_betas.npy")
    condition_means = np.load(destination / "condition_mean_betas.npy")
    condition_indices = np.load(
        destination / "condition_trial_indices.npy"
    )
    repetitions = np.load(destination / "condition_repetitions.npy")
    excluded_rows = np.load(
        destination / "excluded_trial_metadata.npy", allow_pickle=True
    ).tolist()

    assert exports["global_shape"] == [4, 5]
    assert global_betas.shape == (4, 5)
    assert condition_indices.dtype == np.int64
    assert condition_indices.tolist() == [[0, 2, 4], [1, 3, -1]]
    assert repetitions.tolist() == [3, 2]
    assert excluded_rows == [excluded]
    for condition, count in enumerate(repetitions):
        trials = condition_indices[condition, :count]
        assert np.allclose(
            condition_means[:, condition],
            global_betas[:, trials].mean(axis=1),
        )


def test_fit_is_atomic_and_recovers_valid_typed_output(tmp_path: Path):
    _FakeGLMSingle.options.clear()
    experiment, _ = _synthetic_experiment(tmp_path)
    output_root = tmp_path / "output"

    first = fit_hemisphere(
        experiment,
        output_root,
        "lh",
        chunklen=2,
        seed=7,
        model_factory=_FakeGLMSingle,
    )
    second = fit_hemisphere(
        experiment,
        output_root,
        "lh",
        chunklen=2,
        seed=7,
        model_factory=_FakeGLMSingle,
    )

    assert not first["recovered"]
    assert second["recovered"]
    assert first["shape"] == [4, 1, 1, 6]
    assert len(_FakeGLMSingle.options) == 1
    options = _FakeGLMSingle.options[0]
    assert options["wantglmdenoise"] == 1
    assert options["wantfracridge"] == 1
    assert [fold.tolist() for fold in options["xvalscheme"]] == [
        [0],
        [1],
        [2],
    ]
    assert options["sessionindicator"].tolist() == [[1, 2, 3]]
    assert not list((output_root / "glm").glob(".lh.tmp-*"))


def test_fit_quarantines_shape_preserving_tamper_with_manifest_identity(
    tmp_path: Path,
):
    _FakeGLMSingle.options.clear()
    experiment, _ = _synthetic_experiment(tmp_path)
    output_root = tmp_path / "output"
    first = fit_hemisphere(
        experiment,
        output_root,
        "lh",
        chunklen=2,
        seed=7,
        model_factory=_FakeGLMSingle,
    )
    typed_path = Path(first["output"])
    payload = np.load(typed_path, allow_pickle=True).item()
    payload["betasmd"] = np.asarray(payload["betasmd"]) + 1
    np.save(typed_path, payload)

    second = fit_hemisphere(
        experiment,
        output_root,
        "lh",
        chunklen=2,
        seed=7,
        model_factory=_FakeGLMSingle,
        recovery_identity=first,
        require_identity=True,
    )

    assert second["recovered"] is False
    assert second["sha256"] == first["sha256"]
    assert len(_FakeGLMSingle.options) == 2
    assert list((output_root / "glm").glob("lh.invalid-*"))

def test_smoothing_masking_session_split_and_condition_means(tmp_path: Path):
    experiment, _ = _synthetic_experiment(tmp_path)
    output_root = tmp_path / "output"
    typed_results = {}
    for hemisphere in ("lh", "rh"):
        typed_results[hemisphere] = fit_hemisphere(
            experiment,
            output_root,
            hemisphere,
            chunklen=2,
            seed=7,
            model_factory=_FakeGLMSingle,
        )
    runner = _CopySmoothingRunner()
    subjects_dir = tmp_path / "subjects"
    _write_mask(
        subjects_dir / "fsaverage5/label/lh.nsdgeneral.mgz",
        [1, 1, 0, 0],
    )
    _write_mask(
        subjects_dir / "fsaverage5/label/rh.nsdgeneral.mgz",
        [0, 0, 1, 1],
    )

    smoothed = smooth_typed_outputs(
        experiment,
        output_root,
        subjects_dir=subjects_dir,
        smoothing_fwhm=4.0,
        command_runner=runner,
    )
    recovery = {}
    for hemisphere in ("lh", "rh"):
        raw = (
            output_root
            / "surface_betas"
            / f"{hemisphere}.betas_global.fs5.nii.gz"
        )
        recovery[hemisphere] = {
            "typed_sha256": typed_results[hemisphere]["sha256"],
            "raw": _output_identity(raw),
            "smoothed": _output_identity(smoothed[hemisphere]),
        }
    tampered_path = smoothed["lh"]
    tampered_image = nib.load(str(tampered_path))
    nib.save(
        nib.Nifti1Image(
            tampered_image.get_fdata(dtype=np.float32) + 1,
            tampered_image.affine,
        ),
        tampered_path,
    )
    smoothed = smooth_typed_outputs(
        experiment,
        output_root,
        subjects_dir=subjects_dir,
        smoothing_fwhm=4.0,
        command_runner=runner,
        recovery_identities=recovery,
        require_identity=True,
    )

    exports = export_masked_betas(
        experiment,
        output_root,
        smoothed,
        subjects_dir=subjects_dir,
        subject="sub-04",
    )

    assert len(runner.calls) == 3
    assert list(
        (output_root / "surface_betas").glob("lh.*_sm.nii.gz.invalid-*")
    )
    destination = (
        output_root / "masked_betas/full/sub-04/fsaverage5"
    )
    global_betas = np.load(destination / "global_betas.npy")
    condition_means = np.load(destination / "condition_mean_betas.npy")
    condition_indices = np.load(
        destination / "condition_trial_indices.npy"
    )
    assert global_betas.shape == (4, 6)
    assert global_betas.dtype == np.float64
    assert condition_means.shape == (4, 2)
    assert exports["global_shape"] == [4, 6]
    for condition in range(2):
        assert np.allclose(
            condition_means[:, condition],
            global_betas[:, condition_indices[condition]].mean(axis=1),
        )
    for session in range(1, 4):
        assert np.load(
            destination / f"session{session:02d}_betas.npy"
        ).shape == (4, 2)


def test_manifest_refuses_unidentified_nonempty_output_root(tmp_path: Path):
    output_root = tmp_path / "output"
    output_root.mkdir()
    (output_root / "unrelated.txt").write_text("do not overwrite")

    with pytest.raises(ExperimentError, match="nonempty"):
        _initialize_manifest(
            output_root,
            {"analysis": "test"},
            {"valid": True},
            {"inputs": []},
        )


def test_manifest_rejects_legacy_recovery_schema(tmp_path: Path):
    output_root = tmp_path / "output"
    identity = {"analysis": "test"}
    manifest_path, _ = _initialize_manifest(
        output_root,
        identity,
        {"valid": True},
        {"inputs": []},
    )
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["schema_version"] = 1
    manifest_path.write_text(
        json.dumps(manifest),
        encoding="utf-8",
    )

    with pytest.raises(ExperimentError, match="schema is incompatible"):
        _initialize_manifest(
            output_root,
            identity,
            {"valid": True},
            {"inputs": []},
        )


def test_cross_session_output_lock_rejects_concurrent_invocation(
    tmp_path: Path,
):
    experiment, surface_root = _synthetic_experiment(tmp_path)
    surface_check = validate_surface_inputs(experiment)
    output_root = tmp_path / "output"
    competing = SubjectWorkdirLock(
        _output_lock_path(output_root),
        plan_id="competing",
        subject="sub-04",
    )

    with competing:
        with pytest.raises(
            ExperimentError,
            match="cross-session output is locked",
        ):
            run_experiment(
                global_design_path=experiment.source_path,
                surface_roots=surface_root,
                output_root=output_root,
                subject="sub-04",
                subjects_dir=tmp_path / "subjects",
                chunklen=2,
                seed=7,
                prevalidated_experiment=experiment,
                prevalidated_surface_check=surface_check,
                prevalidated_mask_check={
                    "selected_vertices": 4,
                    "inputs": [],
                    "paths": {},
                },
            )

    assert not output_root.exists()
