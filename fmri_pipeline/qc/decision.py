"""QC verdict decision engine and the unified QCRecord container.

Combines quantitative metrics (FD, standardized DVARS), within-session
relative anomalies, and optional visual-agent findings into a single
PASS / REVIEW / FAIL verdict. The agent only screens; humans make the final
call on flagged runs, so FAIL still requires human confirmation before any
run is excluded downstream.
"""

from __future__ import annotations

import json
import math
import tempfile
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional

RECORD_SCHEMA_VERSION = 2


class Verdict(str, Enum):
    PASS = "PASS"
    REVIEW = "REVIEW"
    FAIL = "FAIL"


class CheckpointVerdict(str, Enum):
    PASS = "PASS"
    REVIEW = "REVIEW"
    FAIL = "FAIL"
    ERROR = "ERROR"
    NOT_AVAILABLE = "NOT_AVAILABLE"


DEFAULT_THRESHOLDS: Dict[str, float] = {
    # absolute review lines (one run judged in isolation)
    "mean_fd_mm": 0.3,
    "fd_above_reference_percent": 10.0,
    "stddvars_above_threshold_percent": 5.0,
    # concordant extremes escalate to FAIL (motion pollution suspected)
    "fd_extreme_percent": 20.0,
    "stddvars_extreme_percent": 15.0,
    "fd_extreme_mean_mm": 0.5,
    # visual agent escalation
    "visual_fail_confidence": 0.8,
}

ANOMALY_Z_THRESHOLD = 3.0

_VERDICT_ORDER = {
    Verdict.PASS: 0,
    Verdict.REVIEW: 1,
    Verdict.FAIL: 2,
}


@dataclass
class VisualFinding:
    checkpoint: str
    verdict: CheckpointVerdict
    confidence: Optional[float] = None
    reason: Optional[str] = None
    model: Optional[str] = None
    images: List[str] = field(default_factory=list)
    provenance: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "checkpoint": self.checkpoint,
            "verdict": self.verdict.value,
            "confidence": self.confidence,
            "reason": self.reason,
            "model": self.model,
            "images": list(self.images),
            "provenance": dict(self.provenance),
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "VisualFinding":
        return cls(
            checkpoint=str(data["checkpoint"]),
            verdict=CheckpointVerdict(str(data["verdict"])),
            confidence=(
                None if data.get("confidence") is None
                else float(data["confidence"])
            ),
            reason=data.get("reason"),
            model=data.get("model"),
            images=list(data.get("images", [])),
            provenance=dict(data.get("provenance", {})),
        )


@dataclass
class QCRecord:
    subject: str
    session: str
    run: str
    metrics: Dict[str, Any]
    anomaly: Dict[str, Any]
    visual: List[VisualFinding]
    verdict: Verdict
    reasons: List[str]
    thresholds: Dict[str, float]
    provenance: Dict[str, Any]
    human_label: Optional[str] = None
    human_reviewer: Optional[str] = None
    human_note: Optional[str] = None
    human_timestamp_utc: Optional[str] = None

    def to_dict(self) -> Dict[str, Any]:
        return {
            "schema_version": RECORD_SCHEMA_VERSION,
            "subject": self.subject,
            "session": self.session,
            "run": self.run,
            "metrics": self.metrics,
            "anomaly": self.anomaly,
            "visual": [item.to_dict() for item in self.visual],
            "verdict": self.verdict.value,
            "reasons": list(self.reasons),
            "thresholds": dict(self.thresholds),
            "provenance": self.provenance,
            "human_label": self.human_label,
            "human_reviewer": self.human_reviewer,
            "human_note": self.human_note,
            "human_timestamp_utc": self.human_timestamp_utc,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "QCRecord":
        return cls(
            subject=str(data["subject"]),
            session=str(data["session"]),
            run=str(data["run"]),
            metrics=dict(data.get("metrics", {})),
            anomaly=dict(data.get("anomaly", {})),
            visual=[
                VisualFinding.from_dict(item)
                for item in data.get("visual", [])
            ],
            verdict=Verdict(str(data["verdict"])),
            reasons=list(data.get("reasons", [])),
            thresholds=dict(data.get("thresholds", {})),
            provenance=dict(data.get("provenance", {})),
            human_label=data.get("human_label"),
            human_reviewer=data.get("human_reviewer"),
            human_note=data.get("human_note"),
            human_timestamp_utc=data.get("human_timestamp_utc"),
        )

    def save(self, path: Path) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8",
                                         dir=path.parent, delete=False) as handle:
            temporary = Path(handle.name)
            try:
                json.dump(self.to_dict(), handle, indent=2, ensure_ascii=False)
            except Exception:
                temporary.unlink(missing_ok=True)
                raise
        try:
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)
        return path

    @classmethod
    def load(cls, path: Path) -> "QCRecord":
        with Path(path).open("r", encoding="utf-8") as handle:
            return cls.from_dict(json.load(handle))


def _finite(value: Any) -> bool:
    return isinstance(value, (int, float)) and math.isfinite(float(value))


def decide_verdict(
    *,
    metrics: Mapping[str, Any],
    anomaly_flags: Mapping[str, bool],
    visual_findings: Iterable[VisualFinding] = (),
    thresholds: Mapping[str, float] = DEFAULT_THRESHOLDS,
    visual_requested: bool = True,
) -> tuple:
    """Apply the QC rule table.

    Returns ``(verdict, reasons)``. Rules, in escalating order:

    FAIL when any of:
      - a required metric is missing or non-finite (pipeline output broken);
      - FD and DVARS are *concordantly* extreme (motion pollution suspected);
      - a visual checkpoint failed with confidence >= visual_fail_confidence.

    REVIEW when any of:
      - an absolute metric threshold is exceeded;
      - stdDVARS is extreme while FD stays normal (non-motion artifact);
      - a within-session robust-z anomaly is flagged;
      - a visual checkpoint returned REVIEW / ERROR / low-confidence FAIL;
      - visual QC was requested but no findings were recorded.

    PASS only when nothing fired.
    """

    reasons: List[str] = []
    state = {"verdict": Verdict.PASS}

    def escalate(candidate: Verdict, reason: str) -> None:
        if _VERDICT_ORDER[candidate] > _VERDICT_ORDER[state["verdict"]]:
            state["verdict"] = candidate
        reasons.append(reason)

    mean_fd = metrics.get("mean_fd_mm")
    fd_pct = metrics.get("fd_above_reference_percent")
    dvars_pct = metrics.get("stddvars_above_threshold_percent")

    for name, value in (
        ("mean_fd_mm", mean_fd),
        ("fd_above_reference_percent", fd_pct),
        ("stddvars_above_threshold_percent", dvars_pct),
    ):
        if not _finite(value):
            escalate(
                Verdict.FAIL,
                f"required metric '{name}' missing or non-finite",
            )

    if _finite(mean_fd) and float(mean_fd) > thresholds["mean_fd_mm"]:
        escalate(
            Verdict.REVIEW,
            f"mean FD {float(mean_fd):.3f} mm > {thresholds['mean_fd_mm']:g} mm",
        )
    if _finite(fd_pct) and float(fd_pct) > thresholds["fd_above_reference_percent"]:
        escalate(
            Verdict.REVIEW,
            (
                f"FD>0.5mm in {float(fd_pct):.2f}% volumes > "
                f"{thresholds['fd_above_reference_percent']:g}%"
            ),
        )
    if _finite(dvars_pct) and float(dvars_pct) > thresholds["stddvars_above_threshold_percent"]:
        escalate(
            Verdict.REVIEW,
            (
                f"stdDVARS>1.5 in {float(dvars_pct):.2f}% volumes > "
                f"{thresholds['stddvars_above_threshold_percent']:g}%"
            ),
        )

    fd_extreme = (
        _finite(fd_pct)
        and float(fd_pct) > thresholds["fd_extreme_percent"]
        and _finite(mean_fd)
        and float(mean_fd) > thresholds["fd_extreme_mean_mm"]
    )
    dvars_extreme = (
        _finite(dvars_pct)
        and float(dvars_pct) > thresholds["stddvars_extreme_percent"]
    )
    if fd_extreme and dvars_extreme:
        escalate(
            Verdict.FAIL,
            "concordant extreme motion signal: FD and stdDVARS both far above "
            "reference; suspected heavy motion contamination",
        )
    elif dvars_extreme:
        escalate(
            Verdict.REVIEW,
            "stdDVARS extreme while FD normal; check non-motion BOLD signal "
            "artifacts (spikes, dropout, physiology)",
        )

    for metric_name in sorted(anomaly_flags):
        if anomaly_flags[metric_name]:
            escalate(
                Verdict.REVIEW,
                f"relative outlier within session: {metric_name} "
                f"(robust z > {ANOMALY_Z_THRESHOLD:g})",
            )

    findings = list(visual_findings)
    if visual_requested and not findings:
        escalate(Verdict.REVIEW, "visual QC requested but no findings recorded")
    for finding in findings:
        label = f"visual[{finding.checkpoint}]"
        if finding.verdict is CheckpointVerdict.FAIL:
            confident = (
                finding.confidence is not None
                and float(finding.confidence) >= thresholds["visual_fail_confidence"]
            )
            if confident:
                escalate(
                    Verdict.FAIL,
                    f"{label} FAIL (confidence {finding.confidence:.2f}): "
                    f"{finding.reason or 'no reason given'}",
                )
            else:
                confidence_text = (
                    "n/a"
                    if finding.confidence is None
                    else f"{finding.confidence:.2f}"
                )
                escalate(
                    Verdict.REVIEW,
                    f"{label} FAIL with low confidence ({confidence_text}): "
                    f"{finding.reason or 'no reason given'}",
                )
        elif finding.verdict is CheckpointVerdict.REVIEW:
            escalate(
                Verdict.REVIEW,
                f"{label} REVIEW: {finding.reason or 'no reason given'}",
            )
        elif finding.verdict is CheckpointVerdict.ERROR:
            escalate(
                Verdict.REVIEW,
                f"{label} judge error; manual inspection required",
            )
        elif finding.verdict is CheckpointVerdict.NOT_AVAILABLE:
            escalate(
                Verdict.REVIEW,
                f"{label} image unavailable; cannot verify visually",
            )

    return state["verdict"], reasons
