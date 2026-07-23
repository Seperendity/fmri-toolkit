"""Design-matrix inspection, alignment checks, and beta trial filtering."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Sequence, Tuple, Union

import nibabel as nib
import numpy as np


@dataclass(frozen=True)
class DesignSummary:
    shape: Tuple[int, ...]
    runs: int
    timepoints: int
    conditions: int
    events_per_run: List[int]


def load_design_runs(
    path: Union[Path, str], selected_indices: Sequence[int]
) -> Tuple[List[np.ndarray], DesignSummary]:
    array = np.load(Path(path), mmap_mode="r")
    if array.ndim == 4 and array.shape[0] == 1:
        runs = array[0]
    elif array.ndim == 3:
        runs = array
    else:
        raise ValueError(
            f"unsupported design shape: {array.shape}; expected (1,runs,time,conditions) or (runs,time,conditions)"
        )
    if any(index < 0 or index >= runs.shape[0] for index in selected_indices):
        raise IndexError(f"selected design run index outside 0..{runs.shape[0] - 1}")
    selected = [np.asarray(runs[index]) for index in selected_indices]
    summary = DesignSummary(
        shape=tuple(array.shape),
        runs=int(runs.shape[0]),
        timepoints=int(runs.shape[1]),
        conditions=int(runs.shape[2]),
        events_per_run=[int(np.count_nonzero(run)) for run in runs],
    )
    return selected, summary


def validate_design_alignment(
    design_runs: Sequence[np.ndarray],
    functional_paths: Sequence[Union[Path, str]],
    drop_last_trs: int,
    run_labels: Optional[Sequence[str]] = None,
) -> List[dict]:
    if len(design_runs) != len(functional_paths):
        raise ValueError(
            f"design run count ({len(design_runs)}) does not match functional run count ({len(functional_paths)})"
        )
    labels = (
        list(run_labels)
        if run_labels is not None
        else list(range(1, len(design_runs) + 1))
    )
    if len(labels) != len(design_runs):
        raise ValueError("run label count does not match design run count")
    report = []
    for run_label, design, functional in zip(labels, design_runs, functional_paths):
        image = nib.load(str(functional))
        if len(image.shape) != 4:
            raise ValueError(f"functional run is not 4D: {functional}")
        retained = int(image.shape[3]) - drop_last_trs
        if retained != int(design.shape[0]):
            raise ValueError(
                f"run {run_label}: functional timepoints {image.shape[3]} - {drop_last_trs} != design rows {design.shape[0]}"
            )
        report.append(
            {
                "run": run_label,
                "functional_path": str(functional),
                "functional_timepoints": int(image.shape[3]),
                "drop_last_trs": drop_last_trs,
                "design_rows": int(design.shape[0]),
                "conditions": int(design.shape[1]),
                "events": int(np.count_nonzero(design)),
            }
        )
    return report


def remove_inactive_conditions(
    design_runs: Sequence[np.ndarray],
) -> Tuple[List[np.ndarray], np.ndarray]:
    active = np.any(np.stack([run.any(axis=0) for run in design_runs]), axis=0)
    indices = np.flatnonzero(active)
    return [run[:, active] for run in design_runs], indices


def trial_keep_mask(
    num_runs: int, stimuli_per_run: int, remove_every_n: int
) -> np.ndarray:
    mask = np.ones(num_runs * stimuli_per_run, dtype=bool)
    for run_index in range(num_runs):
        start = run_index * stimuli_per_run
        mask[
            start + remove_every_n - 1 : start + stimuli_per_run : remove_every_n
        ] = False
    return mask
