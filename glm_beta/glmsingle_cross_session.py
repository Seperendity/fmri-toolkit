#!/usr/bin/env python
"""Validate one reviewed design for a cross-session GLMsingle model."""

from __future__ import annotations

import hashlib
import json
import uuid
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import nibabel as nib
import numpy as np

EXPECTED_RUNS = 81
EXPECTED_TIMEPOINTS = 224
EXPECTED_CONDITIONS = 1701
EXPECTED_EVENTS_PER_RUN = 63
EXPECTED_TRIALS = 5103
EXPECTED_SESSIONS = 9
EXPECTED_VERTICES = 10242
EXPECTED_MASKED_VERTICES = 2374
EXPECTED_SESSION_RUN_COUNTS = [9, 12, 10, 9, 9, 9, 8, 6, 9]
SUB04_ACTUAL_ONSETS_TRIALS = 5101
SUB04_ACTUAL_ONSETS_SHORT_RUN_INDICES = (30, 58)
SUB04_ACTUAL_ONSETS_SHORT_RUN_EVENTS = 62
SUB04_ACTUAL_ONSETS_REPETITIONS = {2: 2, 3: 1699}
SUB04_ACTUAL_ONSETS_SESSION_SPANS = {2: 2, 3: 1699}
SUB04_ACTUAL_ONSETS_EXCLUDED_TRIALS = 2
GENERIC_PROFILE = "generic"
SUB04_20260723_PROFILE = "sub04-20260723"
SUB04_20260723_ACTUAL_ONSETS_PROFILE = "sub04-20260723-actual-onsets"
EXPERIMENT_PROFILES = (
    GENERIC_PROFILE,
    SUB04_20260723_PROFILE,
    SUB04_20260723_ACTUAL_ONSETS_PROFILE,
)
HEMISPHERES = ("lh", "rh")
TYPE_D_FILENAME = "TYPED_FITHRF_GLMDENOISE_RR.npy"
TRIAL_METADATA_REQUIRED_FIELDS = frozenset(
    {
        "design_run_index_zero_based",
        "chronological_trial_in_run",
        "condition_column",
        "condition_id",
    }
)
SurfaceRoots = Union[Path, Mapping[str, Path]]


class ExperimentError(RuntimeError):
    """Raised when a reviewed experiment invariant is violated."""


@dataclass(frozen=True)
class RunSpec:
    design_index: int
    session_index: int
    session_label: str
    run_index: int
    run_label: str
    lh_path: Path
    rh_path: Path

    def path_for(self, hemisphere: str) -> Path:
        if hemisphere == "lh":
            return self.lh_path
        if hemisphere == "rh":
            return self.rh_path
        raise ValueError(f"unsupported hemisphere: {hemisphere}")


@dataclass(frozen=True)
class ExperimentDesign:
    profile: str
    source_path: Path
    source_sha256: str
    design: np.ndarray
    condition_ids: np.ndarray
    session_indicator: np.ndarray
    xvalscheme: Tuple[np.ndarray, ...]
    run_specs: Tuple[RunSpec, ...]
    run_metadata: Tuple[dict, ...]
    trial_metadata: Tuple[dict, ...]
    excluded_trial_metadata: Tuple[dict, ...]
    condition_trial_indices: np.ndarray
    condition_repetitions: np.ndarray
    session_offsets: Tuple[dict, ...]
    tr: float
    stimdur: float

    @property
    def trials(self) -> int:
        return int(self.design.sum())


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(8 * 1024 * 1024):
            digest.update(chunk)
    return digest.hexdigest()


def _json_default(value: object) -> object:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"cannot serialize {type(value).__name__}")


def _write_json_atomic(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp-{uuid.uuid4().hex}")
    with temporary.open("w", encoding="utf-8") as handle:
        json.dump(
            payload,
            handle,
            indent=2,
            ensure_ascii=False,
            default=_json_default,
        )
        handle.write("\n")
    temporary.replace(path)


def _save_npy_atomic(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.stem}.tmp-{uuid.uuid4().hex}.npy")
    np.save(temporary, value)
    temporary.replace(path)


def _load_payload(path: Path) -> Dict[str, Any]:
    try:
        array = np.load(path, allow_pickle=True)
    except (OSError, ValueError) as error:
        raise ExperimentError(f"cannot load global design: {path}") from error
    if array.shape != () or array.dtype != object:
        raise ExperimentError("global design must be a scalar object array")
    payload = array.item()
    required = {
        "design",
        "condition_ids",
        "session_indicator",
        "xvalscheme",
        "run_metadata",
        "trial_metadata",
        "tr",
        "stimdur",
    }
    if not isinstance(payload, dict) or not required.issubset(payload):
        missing = sorted(required - set(payload if isinstance(payload, dict) else ()))
        raise ExperimentError(f"global design is missing fields: {missing}")
    return payload


def normalize_experiment_profile(profile: str) -> str:
    normalized = str(profile).strip().lower()
    if normalized not in EXPERIMENT_PROFILES:
        raise ExperimentError(
            f"unsupported experiment profile {profile!r}; choose one of "
            + ", ".join(EXPERIMENT_PROFILES)
        )
    return normalized


def _surface_session_label(acquired_session: object, session_index: int) -> str:
    text = str(acquired_session).lower()
    suffix = (
        text.removeprefix("session-")
        if text.startswith("session-")
        else text.removeprefix("ses-")
        if text.startswith("ses-")
        else str(session_index)
    )
    try:
        return f"ses-{int(suffix):02d}"
    except ValueError as error:
        raise ExperimentError(
            f"invalid acquired_session value: {acquired_session!r}"
        ) from error


def _session_surface_root(
    surface_roots: SurfaceRoots, session_label: str
) -> Path:
    if isinstance(surface_roots, Mapping):
        try:
            root = surface_roots[session_label]
        except KeyError as error:
            raise ExperimentError(
                f"no surface input root was provided for {session_label}"
            ) from error
        return Path(root).expanduser().resolve()
    return Path(surface_roots).expanduser().resolve()


def build_run_specs(
    run_metadata: Sequence[Mapping[str, object]], surface_roots: SurfaceRoots
) -> Tuple[RunSpec, ...]:
    required = {
        "design_run_index_zero_based",
        "session_index",
        "acquired_run_in_session",
    }
    for index, row in enumerate(run_metadata):
        if not isinstance(row, Mapping):
            raise ExperimentError(f"run_metadata row {index} is not a mapping")
        missing = sorted(required - set(row))
        if missing:
            raise ExperimentError(
                f"run_metadata row {index} is missing fields: {missing}"
            )
    ordered = sorted(
        run_metadata, key=lambda row: int(row["design_run_index_zero_based"])
    )
    indices = [int(row["design_run_index_zero_based"]) for row in ordered]
    if indices != list(range(len(ordered))):
        raise ExperimentError("run_metadata must cover every design run exactly once")
    specs = []
    acquired_runs = set()
    for row in ordered:
        design_index = int(row["design_run_index_zero_based"])
        session_index = int(row["session_index"])
        run_index = int(row["acquired_run_in_session"])
        if session_index < 1 or run_index < 1:
            raise ExperimentError(
                f"run {design_index}: session and acquired run must be positive"
            )
        session_label = _surface_session_label(
            row.get("acquired_session"), session_index
        )
        if session_label != f"ses-{session_index:02d}":
            raise ExperimentError(
                f"run {design_index}: acquired session and session_index disagree"
            )
        run_label = f"run-{run_index:02d}"
        acquired_key = (session_label, run_label)
        if acquired_key in acquired_runs:
            raise ExperimentError(
                f"run_metadata repeats acquired run {session_label}/{run_label}"
            )
        acquired_runs.add(acquired_key)
        run_root = (
            _session_surface_root(surface_roots, session_label)
            / session_label
            / run_label
        )
        specs.append(
            RunSpec(
                design_index,
                session_index,
                session_label,
                run_index,
                run_label,
                run_root / "lh.func.fs5.nii.gz",
                run_root / "rh.func.fs5.nii.gz",
            )
        )
    return tuple(specs)


def _chronological_trials(design: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    trial_runs: List[int] = []
    trial_conditions: List[int] = []
    for run_index, run in enumerate(design):
        onset_rows, condition_columns = np.nonzero(run)
        order = np.argsort(onset_rows, kind="stable")
        trial_runs.extend([run_index] * int(order.size))
        trial_conditions.extend(condition_columns[order].astype(int).tolist())
    return (
        np.asarray(trial_runs, dtype=np.int64),
        np.asarray(trial_conditions, dtype=np.int64),
    )


def _chronological_trial_onsets(design: np.ndarray) -> np.ndarray:
    onsets: List[int] = []
    for run in design:
        onset_rows, _ = np.nonzero(run)
        order = np.argsort(onset_rows, kind="stable")
        onsets.extend(onset_rows[order].astype(int).tolist())
    return np.asarray(onsets, dtype=np.int64)


def build_condition_trial_indices(
    design: np.ndarray, expected_repetitions: Optional[int] = None
) -> Tuple[np.ndarray, np.ndarray]:
    if expected_repetitions is not None and expected_repetitions < 1:
        raise ValueError("expected_repetitions must be positive when provided")
    _, conditions = _chronological_trials(design)
    grouped: List[List[int]] = [[] for _ in range(design.shape[2])]
    for trial_index, condition in enumerate(conditions):
        grouped[int(condition)].append(trial_index)
    inactive = [index for index, trials in enumerate(grouped) if not trials]
    if inactive:
        raise ExperimentError(
            f"{len(inactive)} condition columns have no trials"
        )
    repetitions = np.asarray(
        [len(trials) for trials in grouped], dtype=np.int64
    )
    invalid = (
        np.flatnonzero(repetitions != expected_repetitions).tolist()
        if expected_repetitions is not None
        else []
    )
    if invalid:
        raise ExperimentError(
            f"{len(invalid)} conditions do not have {expected_repetitions} trials"
        )
    max_repetitions = int(repetitions.max())
    indices = np.full(
        (design.shape[2], max_repetitions), -1, dtype=np.int64
    )
    for condition, trials in enumerate(grouped):
        indices[condition, : len(trials)] = trials
    return indices, repetitions


def _validate_trial_metadata(
    rows: Sequence[Mapping[str, object]],
    design: np.ndarray,
    condition_ids: np.ndarray,
) -> Tuple[dict, ...]:
    if not isinstance(rows, (list, tuple, np.ndarray)):
        raise ExperimentError("trial_metadata must be a sequence")
    validated = []
    for index, row in enumerate(rows):
        if not isinstance(row, Mapping):
            raise ExperimentError(f"trial_metadata row {index} is not a mapping")
        missing = sorted(TRIAL_METADATA_REQUIRED_FIELDS - set(row))
        if missing:
            raise ExperimentError(
                f"trial_metadata row {index} is missing fields: {missing}"
            )
        validated.append(dict(row))
    try:
        ordered = sorted(
            validated,
            key=lambda row: (
                int(row["design_run_index_zero_based"]),
                int(row["chronological_trial_in_run"]),
            ),
        )
    except (TypeError, ValueError) as error:
        raise ExperimentError(
            "trial_metadata run and chronological trial fields must be integers"
        ) from error
    trial_runs, trial_conditions = _chronological_trials(design)
    trial_onsets = _chronological_trial_onsets(design)
    if len(ordered) != trial_conditions.size:
        raise ExperimentError("trial_metadata length does not match design trials")
    trial_in_run = 0
    previous_run = None
    for trial_index, row in enumerate(ordered):
        run = int(row["design_run_index_zero_based"])
        condition = int(row["condition_column"])
        trial_in_run = 1 if run != previous_run else trial_in_run + 1
        previous_run = run
        if run != int(trial_runs[trial_index]):
            raise ExperimentError(f"trial {trial_index}: run order mismatch")
        if int(row["chronological_trial_in_run"]) != trial_in_run:
            raise ExperimentError(
                f"trial {trial_index}: chronological trial number mismatch"
            )
        if condition != int(trial_conditions[trial_index]):
            raise ExperimentError(f"trial {trial_index}: condition order mismatch")
        if (
            row.get("onset_tr") is not None
            and int(row["onset_tr"]) != int(trial_onsets[trial_index])
        ):
            raise ExperimentError(f"trial {trial_index}: onset TR mismatch")
        if str(row["condition_id"]) != str(condition_ids[condition]):
            raise ExperimentError(f"trial {trial_index}: condition ID mismatch")
    return tuple(dict(row) for row in ordered)


def _validate_excluded_trial_metadata(
    rows: object, condition_ids: np.ndarray
) -> Tuple[dict, ...]:
    if rows is None:
        return ()
    if not isinstance(rows, (list, tuple, np.ndarray)):
        raise ExperimentError("excluded_trial_metadata must be a sequence")
    valid_condition_ids = {str(value) for value in condition_ids}
    validated = []
    for index, row in enumerate(rows):
        if not isinstance(row, Mapping):
            raise ExperimentError(
                f"excluded_trial_metadata row {index} is not a mapping"
            )
        condition_id = str(row.get("condition_id", ""))
        if not condition_id or condition_id not in valid_condition_ids:
            raise ExperimentError(
                f"excluded trial {index} has an unknown condition_id"
            )
        validated.append(dict(row))
    return tuple(validated)


def _session_offsets(
    design: np.ndarray,
    indicator: np.ndarray,
    run_specs: Sequence[RunSpec],
) -> Tuple[dict, ...]:
    flattened = indicator.ravel()
    offsets = []
    start = 0
    for session_index in sorted(np.unique(flattened).astype(int).tolist()):
        run_indices = np.flatnonzero(flattened == session_index)
        count = int(design[run_indices].sum())
        session_labels = {run_specs[index].session_label for index in run_indices}
        if len(session_labels) != 1:
            raise ExperimentError(
                f"session indicator {session_index} maps to multiple acquired sessions"
            )
        session_label = session_labels.pop()
        offsets.append(
            {
                "session_index": session_index,
                "session": session_label.removeprefix("ses-"),
                "session_label": session_label,
                "run_indices_zero_based": run_indices.astype(int).tolist(),
                "run_labels": [run_specs[index].run_label for index in run_indices],
                "start": start,
                "end_exclusive": start + count,
                "num_stimuli": count,
            }
        )
        start += count
    if start != int(design.sum()):
        raise ExperimentError("session offsets do not cover every trial")
    return tuple(offsets)


def load_experiment_design(
    global_design_path: Path,
    surface_roots: SurfaceRoots,
    *,
    profile: str = GENERIC_PROFILE,
) -> ExperimentDesign:
    profile = normalize_experiment_profile(profile)
    global_design_path = global_design_path.expanduser().resolve()
    payload = _load_payload(global_design_path)
    design = np.asarray(payload["design"])
    if design.ndim != 3:
        raise ExperimentError(f"invalid global design shape: {design.shape}")
    if any(size < 1 for size in design.shape):
        raise ExperimentError(
            f"global design dimensions must be positive: {design.shape}"
        )
    try:
        finite = np.isfinite(design).all()
        binary = np.isin(design, (0, 1)).all()
    except TypeError as error:
        raise ExperimentError("global design must be a numeric array") from error
    if not finite or not binary:
        raise ExperimentError("global design must be finite and binary")
    if np.any(np.count_nonzero(design, axis=2) > 1):
        raise ExperimentError("global design has overlapping conditions at one TR")

    condition_ids = np.asarray(payload["condition_ids"])
    if condition_ids.shape != (design.shape[2],):
        raise ExperimentError("condition_ids do not match design columns")
    if len({str(item) for item in condition_ids}) != condition_ids.size:
        raise ExperimentError("condition_ids must be unique")

    raw_indicator = np.asarray(payload["session_indicator"])
    if raw_indicator.shape != (1, design.shape[0]):
        raise ExperimentError("session_indicator must have shape (1, runs)")
    try:
        numeric_indicator = np.asarray(raw_indicator, dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ExperimentError("session_indicator must be numeric") from error
    if not np.isfinite(numeric_indicator).all() or not np.equal(
        numeric_indicator, np.floor(numeric_indicator)
    ).all():
        raise ExperimentError("session_indicator must contain finite integers")
    indicator = numeric_indicator.astype(np.int64)
    sessions = np.unique(indicator)
    if sessions.size < 2:
        raise ExperimentError("cross-session design must contain at least two sessions")
    if not np.array_equal(sessions, np.arange(1, int(sessions.max()) + 1)):
        raise ExperimentError("session labels must be contiguous and 1-based")
    if np.any(np.diff(indicator.ravel()) < 0):
        raise ExperimentError(
            "session_indicator runs must form chronological contiguous blocks"
        )

    folds_list = []
    for fold_index, fold in enumerate(
        np.asarray(payload["xvalscheme"], dtype=object)
    ):
        try:
            numeric_fold = np.asarray(fold, dtype=np.float64).ravel()
        except (TypeError, ValueError) as error:
            raise ExperimentError(
                f"xval fold {fold_index + 1} must be numeric"
            ) from error
        if not np.isfinite(numeric_fold).all() or not np.equal(
            numeric_fold, np.floor(numeric_fold)
        ).all():
            raise ExperimentError(
                f"xval fold {fold_index + 1} must contain finite integers"
            )
        folds_list.append(numeric_fold.astype(np.int64))
    folds = tuple(folds_list)
    if len(folds) != sessions.size:
        raise ExperimentError("xvalscheme must have one fold per session")
    for session_index, fold in enumerate(folds, start=1):
        expected = np.flatnonzero(indicator.ravel() == session_index)
        if not np.array_equal(fold, expected):
            raise ExperimentError(
                f"xval fold {session_index} is not leave-one-session-out"
            )
    if not np.array_equal(np.sort(np.concatenate(folds)), np.arange(design.shape[0])):
        raise ExperimentError("xvalscheme does not cover every run exactly once")

    events_per_run = design.sum(axis=(1, 2)).astype(int)
    if np.any(events_per_run == 0):
        raise ExperimentError("every global design run must contain at least one event")
    run_metadata = tuple(dict(row) for row in payload["run_metadata"])
    if len(run_metadata) != design.shape[0]:
        raise ExperimentError("run_metadata length does not match design runs")
    run_specs = build_run_specs(run_metadata, surface_roots)
    for spec in run_specs:
        if spec.session_index != int(indicator[0, spec.design_index]):
            raise ExperimentError(
                f"run {spec.design_index}: metadata disagrees with indicator"
            )
        row = run_metadata[spec.design_index]
        if (
            row.get("n_volumes") is not None
            and int(row["n_volumes"]) != design.shape[1]
        ):
            raise ExperimentError(
                f"run {spec.design_index}: n_volumes disagrees with design"
            )
        if (
            row.get("n_image_onsets") is not None
            and int(row["n_image_onsets"]) != int(events_per_run[spec.design_index])
        ):
            raise ExperimentError(
                f"run {spec.design_index}: n_image_onsets disagrees with design"
            )

    trial_metadata = _validate_trial_metadata(
        payload["trial_metadata"], design, condition_ids
    )
    excluded_trial_metadata = _validate_excluded_trial_metadata(
        payload.get("excluded_trial_metadata"), condition_ids
    )
    expected_repetitions = 3 if profile == SUB04_20260723_PROFILE else None
    condition_trial_indices, condition_repetitions = build_condition_trial_indices(
        design, expected_repetitions=expected_repetitions
    )
    offsets = _session_offsets(design, indicator, run_specs)

    try:
        tr = float(payload["tr"])
        stimdur = float(payload["stimdur"])
    except (TypeError, ValueError) as error:
        raise ExperimentError("TR and stimdur must be numeric") from error
    if not np.isfinite([tr, stimdur]).all() or tr <= 0 or stimdur <= 0:
        raise ExperimentError("TR and stimdur must be finite and positive")

    if profile == SUB04_20260723_PROFILE:
        actual = (
            design.shape,
            int(design.sum()),
            int(sessions.size),
            events_per_run.tolist(),
            [len(offset["run_indices_zero_based"]) for offset in offsets],
        )
        expected = (
            (EXPECTED_RUNS, EXPECTED_TIMEPOINTS, EXPECTED_CONDITIONS),
            EXPECTED_TRIALS,
            EXPECTED_SESSIONS,
            [EXPECTED_EVENTS_PER_RUN] * EXPECTED_RUNS,
            EXPECTED_SESSION_RUN_COUNTS,
        )
        if actual != expected:
            raise ExperimentError(
                f"design does not match the fixed sub-04 experiment: {actual}"
            )
        if tr != 1.5 or stimdur != 3.0:
            raise ExperimentError("TR/stimdur must be 1.5/3.0 seconds")
        for condition in range(design.shape[2]):
            runs = np.flatnonzero(design[:, :, condition].sum(axis=1))
            if np.unique(indicator.ravel()[runs]).size != 3:
                raise ExperimentError(
                    f"condition {condition} does not span three sessions"
                )
    elif profile == SUB04_20260723_ACTUAL_ONSETS_PROFILE:
        expected_events = [EXPECTED_EVENTS_PER_RUN] * EXPECTED_RUNS
        for run_index in SUB04_ACTUAL_ONSETS_SHORT_RUN_INDICES:
            expected_events[run_index] = SUB04_ACTUAL_ONSETS_SHORT_RUN_EVENTS
        repetition_values, repetition_counts = np.unique(
            condition_repetitions, return_counts=True
        )
        repetition_distribution = dict(
            zip(
                repetition_values.astype(int).tolist(),
                repetition_counts.astype(int).tolist(),
            )
        )
        condition_session_counts = np.asarray(
            [
                np.unique(
                    indicator.ravel()[
                        np.flatnonzero(design[:, :, condition].sum(axis=1))
                    ]
                ).size
                for condition in range(design.shape[2])
            ],
            dtype=np.int64,
        )
        span_values, span_counts = np.unique(
            condition_session_counts, return_counts=True
        )
        span_distribution = dict(
            zip(
                span_values.astype(int).tolist(),
                span_counts.astype(int).tolist(),
            )
        )
        actual = (
            design.shape,
            int(design.sum()),
            int(sessions.size),
            events_per_run.tolist(),
            [len(offset["run_indices_zero_based"]) for offset in offsets],
            repetition_distribution,
            span_distribution,
            len(excluded_trial_metadata),
        )
        expected = (
            (EXPECTED_RUNS, EXPECTED_TIMEPOINTS, EXPECTED_CONDITIONS),
            SUB04_ACTUAL_ONSETS_TRIALS,
            EXPECTED_SESSIONS,
            expected_events,
            EXPECTED_SESSION_RUN_COUNTS,
            SUB04_ACTUAL_ONSETS_REPETITIONS,
            SUB04_ACTUAL_ONSETS_SESSION_SPANS,
            SUB04_ACTUAL_ONSETS_EXCLUDED_TRIALS,
        )
        if actual != expected:
            raise ExperimentError(
                "design does not match the actual-onset sub-04 experiment: "
                f"{actual}"
            )
        if tr != 1.5 or stimdur != 3.0:
            raise ExperimentError("TR/stimdur must be 1.5/3.0 seconds")
        short_condition_ids = {
            str(condition_ids[index])
            for index in np.flatnonzero(
                condition_repetitions == min(SUB04_ACTUAL_ONSETS_REPETITIONS)
            )
        }
        excluded_condition_ids = {
            str(row["condition_id"]) for row in excluded_trial_metadata
        }
        if excluded_condition_ids != short_condition_ids:
            raise ExperimentError(
                "excluded trials do not match the two-repeat conditions"
            )
        try:
            excluded_runs = {
                (
                    _surface_session_label(
                        row["acquired_session"],
                        int(str(row["acquired_session"]).split("-")[-1]),
                    ),
                    int(row["acquired_run_in_session"]),
                )
                for row in excluded_trial_metadata
            }
        except (KeyError, TypeError, ValueError) as error:
            raise ExperimentError(
                "excluded trials have invalid session/run metadata"
            ) from error
        short_runs = {
            (run_specs[index].session_label, run_specs[index].run_index)
            for index in np.flatnonzero(
                events_per_run == SUB04_ACTUAL_ONSETS_SHORT_RUN_EVENTS
            )
        }
        if excluded_runs != short_runs:
            raise ExperimentError(
                "excluded trials do not match the two 62-event runs"
            )

    return ExperimentDesign(
        profile=profile,
        source_path=global_design_path,
        source_sha256=_sha256(global_design_path),
        design=design,
        condition_ids=condition_ids,
        session_indicator=indicator,
        xvalscheme=folds,
        run_specs=run_specs,
        run_metadata=run_metadata,
        trial_metadata=trial_metadata,
        excluded_trial_metadata=excluded_trial_metadata,
        condition_trial_indices=condition_trial_indices,
        condition_repetitions=condition_repetitions,
        session_offsets=offsets,
        tr=tr,
        stimdur=stimdur,
    )


def validate_surface_inputs(
    experiment: ExperimentDesign,
    *,
    check_finite: bool = True,
    content_hash: bool = True,
) -> dict:
    rows = []
    geometry: Dict[str, Tuple[Tuple[int, ...], np.ndarray]] = {}
    for spec in experiment.run_specs:
        for hemisphere in HEMISPHERES:
            path = spec.path_for(hemisphere)
            if not path.is_file():
                raise ExperimentError(f"missing surface input: {path}")
            image = nib.load(str(path))
            if len(image.shape) != 4 or image.shape[-1] != experiment.design.shape[1]:
                raise ExperimentError(f"invalid surface shape {image.shape}: {path}")
            current = (tuple(image.shape[:3]), image.affine)
            if hemisphere in geometry:
                shape, affine = geometry[hemisphere]
                if current[0] != shape or not np.allclose(current[1], affine):
                    raise ExperimentError(
                        f"surface geometry differs within {hemisphere}: {path}"
                    )
            else:
                geometry[hemisphere] = current
            if check_finite:
                data = image.get_fdata(dtype=np.float32)
                if not np.isfinite(data).all():
                    raise ExperimentError(f"nonfinite surface input: {path}")
                del data
            stat = path.stat()
            rows.append(
                {
                    "design_index": spec.design_index,
                    "session": spec.session_label,
                    "run": spec.run_label,
                    "hemisphere": hemisphere,
                    "path": str(path),
                    "shape": list(image.shape),
                    "dtype": str(image.get_data_dtype()),
                    "size_bytes": stat.st_size,
                    "mtime_ns": stat.st_mtime_ns,
                    "sha256": _sha256(path) if content_hash else None,
                }
            )
    if experiment.profile != GENERIC_PROFILE:
        for hemisphere, (shape, _) in geometry.items():
            if shape != (EXPECTED_VERTICES, 1, 1):
                raise ExperimentError(
                    f"{hemisphere} geometry is {shape}, expected "
                    f"({EXPECTED_VERTICES}, 1, 1)"
                )
    return {
        "valid": True,
        "runs": len(experiment.run_specs),
        "functional_files": len(rows),
        "checked_finite": check_finite,
        "content_hashed": content_hash,
        "inputs": rows,
    }


def _repetition_summary(repetitions: np.ndarray) -> dict:
    values, counts = np.unique(repetitions, return_counts=True)
    return {
        "min": int(repetitions.min()),
        "max": int(repetitions.max()),
        "distribution": {
            str(int(value)): int(count)
            for value, count in zip(values, counts)
        },
    }


def experiment_summary(experiment: ExperimentDesign, surface_check: dict) -> dict:
    return {
        "valid": True,
        "profile": experiment.profile,
        "global_design": str(experiment.source_path),
        "global_design_sha256": experiment.source_sha256,
        "runs": int(experiment.design.shape[0]),
        "timepoints_per_run": int(experiment.design.shape[1]),
        "conditions": int(experiment.design.shape[2]),
        "events_per_run": np.unique(
            experiment.design.sum(axis=(1, 2)).astype(int)
        ).tolist(),
        "trials": experiment.trials,
        "condition_repetitions": _repetition_summary(
            experiment.condition_repetitions
        ),
        "excluded_trials": len(experiment.excluded_trial_metadata),
        "sessions": int(np.unique(experiment.session_indicator).size),
        "session_run_counts": [
            len(offset["run_indices_zero_based"])
            for offset in experiment.session_offsets
        ],
        "xval_folds": [fold.tolist() for fold in experiment.xvalscheme],
        "surface_files": int(surface_check["functional_files"]),
        "surface_inputs_finite": bool(surface_check["checked_finite"]),
        "tr": experiment.tr,
        "stimdur": experiment.stimdur,
    }
