from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

from fmri_pipeline.design import (
    chronological_condition_indices,
    load_design_condition_ids,
    load_design_runs,
    remove_inactive_conditions,
    stimuli_per_run_counts,
    trial_keep_mask,
    validate_design_alignment,
)


def test_design_alignment_and_inactive_condition_removal(tmp_path: Path):
    design = np.zeros((1, 2, 5, 4), dtype=np.float32)
    design[0, 0, 0, 1] = 1
    design[0, 1, 1, 2] = 1
    design_path = tmp_path / "design.npy"
    np.save(design_path, design)
    runs, summary = load_design_runs(design_path, [0, 1])
    assert summary.runs == 2
    assert summary.events_per_run == [1, 1]
    trimmed, indices = remove_inactive_conditions(runs)
    assert indices.tolist() == [1, 2]
    assert trimmed[0].shape == (5, 2)

    paths = []
    for index in range(2):
        path = tmp_path / f"run-{index}.nii.gz"
        nib.save(
            nib.Nifti1Image(np.zeros((2, 2, 2, 7), dtype=np.float32), np.eye(4)), path
        )
        paths.append(path)
    report = validate_design_alignment(
        runs,
        paths,
        drop_last_trs=2,
        expected_events_per_run=1,
    )
    assert [row["design_rows"] for row in report] == [5, 5]

    with pytest.raises(ValueError, match="expects 2"):
        validate_design_alignment(
            runs, paths, drop_last_trs=2, expected_events_per_run=2
        )
    nonbinary = [run.copy() for run in runs]
    nonbinary[0][0, 1] = 0.5
    with pytest.raises(ValueError, match="not binary"):
        validate_design_alignment(nonbinary, paths, drop_last_trs=2)
    overlapping = [run.copy() for run in runs]
    overlapping[0][0, 0] = 1
    with pytest.raises(ValueError, match="multiple active conditions"):
        validate_design_alignment(overlapping, paths, drop_last_trs=2)


def test_trial_keep_mask_matches_repository_rule():
    mask = trial_keep_mask(1, stimuli_per_run=105, remove_every_n=21)
    assert np.flatnonzero(~mask).tolist() == [20, 41, 62, 83, 104]
    assert int(mask.sum()) == 100


def test_trial_keep_mask_can_keep_every_trial():
    mask = trial_keep_mask(2, stimuli_per_run=63, remove_every_n=None)
    assert mask.shape == (126,)
    assert mask.all()


def test_variable_trial_counts_are_applied_within_each_run():
    counts = stimuli_per_run_counts(3, [2, 3, 1])
    assert counts == [2, 3, 1]

    mask = trial_keep_mask(3, stimuli_per_run=counts, remove_every_n=2)
    assert np.flatnonzero(~mask).tolist() == [1, 3]
    assert int(mask.sum()) == 4


def test_design_alignment_accepts_per_run_counts_and_from_design(tmp_path: Path):
    designs = [np.zeros((4, 3), dtype=np.uint8) for _ in range(2)]
    designs[0][0, 0] = 1
    designs[1][0, 1] = 1
    designs[1][2, 2] = 1
    paths = []
    for index in range(2):
        path = tmp_path / f"variable-{index}.nii.gz"
        nib.save(
            nib.Nifti1Image(np.zeros((2, 2, 2, 4), dtype=np.float32), np.eye(4)),
            path,
        )
        paths.append(path)

    report = validate_design_alignment(
        designs,
        paths,
        drop_last_trs=0,
        expected_events_per_run=[1, 2],
    )
    assert [row["events"] for row in report] == [1, 2]
    validate_design_alignment(
        designs,
        paths,
        drop_last_trs=0,
        expected_events_per_run="from_design",
    )


def test_condition_ids_follow_run_and_onset_order(tmp_path: Path):
    design = np.zeros((2, 4, 3), dtype=np.uint8)
    design[0, 0, 1] = 1
    design[0, 2, 0] = 1
    design[1, 1, 2] = 1
    path = tmp_path / "metadata-design.npy"
    np.save(
        path,
        {
            "design": design,
            "condition_ids": np.asarray(["image-a", "image-b", "image-c"]),
        },
    )

    runs, _ = load_design_runs(path, [0, 1])
    condition_ids = load_design_condition_ids(path)
    columns = chronological_condition_indices(runs)

    assert condition_ids is not None
    assert condition_ids[columns].tolist() == ["image-b", "image-a", "image-c"]


def test_load_design_runs_accepts_standardized_metadata_payload(tmp_path: Path):
    design = np.zeros((2, 4, 3), dtype=np.uint8)
    design[0, 1, 0] = 1
    design[1, 2, 1] = 1
    path = tmp_path / "session-01_design.npy"
    np.save(path, {"format_version": 1, "design": design})

    runs, summary = load_design_runs(path, [0, 1])

    assert len(runs) == 2
    assert np.array_equal(runs[0], design[0])
    assert np.array_equal(runs[1], design[1])
    assert summary.shape == (2, 4, 3)
    assert summary.events_per_run == [1, 1]
