"""Within-session relative anomaly detection using robust statistics.

Flags runs whose QC metrics are outliers relative to sibling runs of the
same session/protocol. Uses the median/MAD-based robust z-score so a few
bad runs cannot contaminate the reference statistics. Groups smaller than
``min_group_size`` are skipped: MAD is not stable enough for decision-making
on tiny samples.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, Mapping, Optional, Sequence

import numpy as np


ROBUST_Z_CONSTANT = 0.6745
DEFAULT_ANOMALY_METRICS = (
    "mean_fd_mm",
    "fd_above_reference_percent",
    "stddvars_above_threshold_percent",
)
DEFAULT_Z_THRESHOLD = 3.0
DEFAULT_MIN_GROUP_SIZE = 5


@dataclass
class MetricAnomaly:
    metric: str
    value: float
    group_median: Optional[float]
    group_mad: Optional[float]
    robust_z: Optional[float]
    flagged: bool
    note: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "metric": self.metric,
            "value": self.value,
            "group_median": self.group_median,
            "group_mad": self.group_mad,
            "robust_z": self.robust_z,
            "flagged": self.flagged,
            "note": self.note,
        }


@dataclass
class RunAnomaly:
    run: str
    group_size: int
    metrics: Dict[str, MetricAnomaly] = field(default_factory=dict)

    @property
    def flagged_metrics(self) -> Sequence[str]:
        return [name for name, item in self.metrics.items() if item.flagged]

    @property
    def skipped_reason(self) -> Optional[str]:
        for item in self.metrics.values():
            if item.note and item.note.startswith("skipped"):
                return item.note
        return None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "run": self.run,
            "group_size": self.group_size,
            "metrics": {
                name: item.to_dict() for name, item in self.metrics.items()
            },
        }


def _median(values: Sequence[float]) -> float:
    ordered = sorted(values)
    count = len(ordered)
    middle = count // 2
    if count % 2:
        return float(ordered[middle])
    return 0.5 * (float(ordered[middle - 1]) + float(ordered[middle]))


def _mad(values: Sequence[float], median: float) -> float:
    return _median([abs(float(value) - median) for value in values])


def robust_z(value: float, values: Sequence[float]) -> tuple:
    """Return ``(robust_z, median, mad, note)`` for ``value`` within ``values``.

    The robust z-score is ``0.6745 * (x - median) / MAD``, which equals one
    standard deviation under a normal distribution. Degenerate cases (MAD of
    zero) never flag when the value matches the median and always flag
    upward deviations otherwise.
    """

    median = _median(values)
    mad = _mad(values, median)
    if mad <= float(np.finfo(np.float64).eps):
        if float(value) == median:
            return 0.0, median, mad, None
        deviation = float(value) - median
        note = (
            "degenerate MAD (zero); flagged by upward deviation from median"
            if deviation > 0
            else "degenerate MAD (zero); downward deviation from median"
        )
        sign = 1.0 if deviation > 0 else -1.0
        return sign * float("inf"), median, mad, note
    z = ROBUST_Z_CONSTANT * (float(value) - median) / mad
    return z, median, mad, None


def detect_session_anomalies(
    run_metrics: Mapping[str, Mapping[str, Any]],
    *,
    metrics: Sequence[str] = DEFAULT_ANOMALY_METRICS,
    min_group_size: int = DEFAULT_MIN_GROUP_SIZE,
    z_threshold: float = DEFAULT_Z_THRESHOLD,
) -> Dict[str, RunAnomaly]:
    """Compare each run's metrics against its session siblings.

    ``run_metrics`` maps run label -> metric mapping (missing metrics are
    recorded as unflagged with a note). Returns one :class:`RunAnomaly` per
    run; ``flagged`` is True when ``robust_z > z_threshold`` (one-sided:
    only unusually high values indicate quality problems).
    """

    group_size = len(run_metrics)
    results: Dict[str, RunAnomaly] = {}
    too_small = group_size < min_group_size
    skip_note = (
        f"skipped: session group has {group_size} runs (< {min_group_size}); "
        "MAD-based comparison unreliable"
        if too_small
        else None
    )

    for metric_name in metrics:
        available = {
            run: float(values[metric_name])
            for run, values in run_metrics.items()
            if isinstance(values.get(metric_name), (int, float))
            and bool(np.isfinite(values[metric_name]))
        }
        pool = list(available.values())
        for run, values in run_metrics.items():
            result = results.setdefault(
                run, RunAnomaly(run=run, group_size=group_size)
            )
            raw = values.get(metric_name)
            if not isinstance(raw, (int, float)) or not bool(
                np.isfinite(raw)
            ):
                result.metrics[metric_name] = MetricAnomaly(
                    metric=metric_name,
                    value=float("nan") if raw is None else float(raw),
                    group_median=None,
                    group_mad=None,
                    robust_z=None,
                    flagged=False,
                    note="metric unavailable",
                )
                continue
            if too_small or len(pool) < min_group_size:
                result.metrics[metric_name] = MetricAnomaly(
                    metric=metric_name,
                    value=float(raw),
                    group_median=None,
                    group_mad=None,
                    robust_z=None,
                    flagged=False,
                    note=skip_note or "skipped: too few comparable runs",
                )
                continue
            z, median, mad, note = robust_z(float(raw), pool)
            result.metrics[metric_name] = MetricAnomaly(
                metric=metric_name,
                value=float(raw),
                group_median=median,
                group_mad=mad,
                robust_z=z,
                flagged=bool(z > z_threshold),
                note=note,
            )
    return results
