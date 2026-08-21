"""Quality control: quantitative metrics, visual reports, and automated judging."""

from .metrics import (
    FD_REFERENCE_MM,
    FD_RADIUS_MM,
    STD_DVARS_THRESHOLD,
    TemporalQC,
    compute_framewise_displacement,
    compute_standardized_dvars,
    compute_temporal_metrics,
)
from .report import (
    Reportlet,
    write_preprocessing_qc_report,
)

__all__ = [
    "FD_REFERENCE_MM",
    "FD_RADIUS_MM",
    "STD_DVARS_THRESHOLD",
    "Reportlet",
    "TemporalQC",
    "compute_framewise_displacement",
    "compute_standardized_dvars",
    "compute_temporal_metrics",
    "write_preprocessing_qc_report",
]
