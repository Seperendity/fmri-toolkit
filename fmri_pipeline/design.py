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


def load_design_array(path: Union[Path, str]) -> np.ndarray:
    design_path = Path(path)
    try:
        array = np.load(design_path, mmap_mode="r")
    except ValueError as error:
        # Standardized session-design files are scalar object arrays containing
        # metadata plus the actual matrix in the ``design`` field. Object arrays
        # cannot be memory-mapped, so load these trusted local files explicitly.
        if "Python objects in dtype" not in str(error):
            raise
        payload_array = np.load(design_path, allow_pickle=True)
        if payload_array.shape != () or payload_array.dtype != object:
            raise ValueError(
                f"unsupported object design payload in {design_path}"
            ) from error
        payload = payload_array.item()
        if not isinstance(payload, dict) or "design" not in payload:
            raise ValueError(
                f"object design payload must contain a design field: {design_path}"
            ) from error
        array = np.asarray(payload["design"])
    return array


def load_design_condition_ids(
    path: Union[Path, str],
) -> Optional[np.ndarray]:
    """Load condition labels when a standardized design payload provides them."""
    design_path = Path(path)
    payload_array = np.load(design_path, allow_pickle=True)
    if payload_array.shape != () or payload_array.dtype != object:
        return None
    payload = payload_array.item()
    if not isinstance(payload, dict) or "condition_ids" not in payload:
        return None
    design = np.asarray(payload.get("design"))
    if design.ndim == 4 and design.shape[0] == 1:
        design = design[0]
    if design.ndim != 3:
        raise ValueError(
            f"cannot validate condition_ids against design shape {design.shape}: "
            f"{design_path}"
        )
    condition_ids = np.asarray(payload["condition_ids"], dtype=str)
    if condition_ids.shape != (design.shape[2],):
        raise ValueError(
            f"condition_ids shape {condition_ids.shape} does not match "
            f"{design.shape[2]} design columns: {design_path}"
        )
    if any(not value for value in condition_ids.tolist()):
        raise ValueError(f"condition_ids contains an empty value: {design_path}")
    if np.unique(condition_ids).size != condition_ids.size:
        raise ValueError(f"condition_ids must be unique: {design_path}")
    return condition_ids


def load_design_runs(
    path: Union[Path, str], selected_indices: Sequence[int]
) -> Tuple[List[np.ndarray], DesignSummary]:
    array = load_design_array(path)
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


def chronological_condition_indices(
    design_runs: Sequence[np.ndarray],
) -> np.ndarray:
    """Return design-column indices in GLMsingle's run/onset trial order."""
    ordered: List[int] = []
    for design in design_runs:
        onset_rows, condition_columns = np.nonzero(design)
        order = np.argsort(onset_rows, kind="stable")
        ordered.extend(condition_columns[order].astype(int).tolist())
    return np.asarray(ordered, dtype=np.int64)


def stimuli_per_run_counts(
    num_runs: int,
    stimuli_per_run: Union[int, Sequence[int]],
) -> List[int]:
    """Normalize a uniform or per-run trial-count rule."""
    if isinstance(stimuli_per_run, int) and not isinstance(stimuli_per_run, bool):
        counts = [stimuli_per_run] * num_runs
    elif isinstance(stimuli_per_run, Sequence) and not isinstance(
        stimuli_per_run, (str, bytes)
    ):
        counts = list(stimuli_per_run)
    else:
        raise ValueError("stimuli_per_run must be an integer or sequence of integers")
    if len(counts) != num_runs:
        raise ValueError(
            f"stimuli_per_run has {len(counts)} entries but there are {num_runs} runs"
        )
    if any(
        not isinstance(count, int) or isinstance(count, bool) or count <= 0
        for count in counts
    ):
        raise ValueError("stimuli_per_run values must be positive integers")
    return counts


def validate_design_alignment(
    design_runs: Sequence[np.ndarray],
    functional_paths: Sequence[Union[Path, str]],
    drop_last_trs: int,
    run_labels: Optional[Sequence[str]] = None,
    expected_events_per_run: Optional[Union[int, Sequence[int], str]] = None,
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
    if expected_events_per_run == "from_design":
        expected_counts = [int(np.count_nonzero(run)) for run in design_runs]
    elif expected_events_per_run is not None:
        expected_counts = stimuli_per_run_counts(
            len(design_runs), expected_events_per_run
        )
    else:
        expected_counts = None
    report = []
    for run_position, (run_label, design, functional) in enumerate(
        zip(labels, design_runs, functional_paths)
    ):
        if not np.isfinite(design).all():
            raise ValueError(f"run {run_label}: design contains NaN or Inf")
        if not np.isin(design, (0, 1)).all():
            raise ValueError(f"run {run_label}: design is not binary")
        if np.any(np.count_nonzero(design, axis=1) > 1):
            raise ValueError(
                f"run {run_label}: design has multiple active conditions in one TR"
            )
        events = int(np.count_nonzero(design))
        expected_events = (
            expected_counts[run_position] if expected_counts is not None else None
        )
        if expected_events is not None and events != expected_events:
            raise ValueError(
                f"run {run_label}: design has {events} events but the configured "
                f"paradigm expects {expected_events}"
            )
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
                "events": events,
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
    num_runs: int,
    stimuli_per_run: Union[int, Sequence[int]],
    remove_every_n: Optional[int],
) -> np.ndarray:
    counts = stimuli_per_run_counts(num_runs, stimuli_per_run)
    mask = np.ones(sum(counts), dtype=bool)
    if remove_every_n is None:
        return mask
    start = 0
    for count in counts:
        mask[start + remove_every_n - 1 : start + count : remove_every_n] = False
        start += count
    return mask
