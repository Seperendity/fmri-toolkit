"""Session-level QC judging orchestration.

Reads the existing ``preprocessing_visual_qc.json`` report payload,
recomputes standardized DVARS from the motion-corrected BOLD when
available, runs within-session relative anomaly detection, optionally
consults a visual QC agent, and writes one :class:`QCRecord` per run plus
a summary CSV under ``<qc_dir>/qc_judge/``.
"""

from __future__ import annotations

import csv
import json
import subprocess
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence

from .anomaly import detect_session_anomalies
from .annotations import migrate_legacy, read_events, refresh_compatibility
from .evidence import file_digest, fingerprint, freeze_evidence, source_identity, write_once
from .decision import (
    ANOMALY_Z_THRESHOLD,
    DEFAULT_THRESHOLDS,
    QCRecord,
    Verdict,
    VisualFinding,
    decide_verdict,
)
from .metrics import compute_standardized_dvars

JUDGE_DIRNAME = "qc_judge"
RECORD_SCHEMA_VERSION = 2

VisualAgent = Callable[[Mapping[str, Any]], List[VisualFinding]]


@dataclass
class JudgeSummary:
    subject: str
    session: str
    records: List[QCRecord]
    output_dir: Path

    def counts(self) -> Dict[str, int]:
        counts = {verdict.value: 0 for verdict in Verdict}
        for record in self.records:
            counts[record.verdict.value] += 1
        return counts

    def write_summary_csv(self) -> Path:
        path = self.output_dir / "qc_judge_summary.csv"
        fieldnames = [
            "subject",
            "session",
            "run",
            "verdict",
            "mean_fd_mm",
            "fd_above_reference_percent",
            "stddvars_above_threshold_percent",
            "anomaly_flags",
            "visual_verdicts",
            "reasons",
            "human_label",
        ]
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for record in sorted(self.records, key=lambda item: item.run):
                flags = [
                    name
                    for name, flagged in (
                        record.anomaly.get("flags", {})
                    ).items()
                    if flagged
                ]
                writer.writerow(
                    {
                        "subject": record.subject,
                        "session": record.session,
                        "run": record.run,
                        "verdict": record.verdict.value,
                        "mean_fd_mm": record.metrics.get("mean_fd_mm"),
                        "fd_above_reference_percent": record.metrics.get(
                            "fd_above_reference_percent"
                        ),
                        "stddvars_above_threshold_percent": record.metrics.get(
                            "stddvars_above_threshold_percent"
                        ),
                        "anomaly_flags": ";".join(flags),
                        "visual_verdicts": ";".join(
                            f"{item.checkpoint}:{item.verdict.value}"
                            for item in record.visual
                        ),
                        "reasons": "; ".join(record.reasons),
                        "human_label": record.human_label or "",
                    }
                )
        return path


def _git_commit() -> Optional[str]:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        ).stdout.strip()
    except Exception:
        return None


def _package_version() -> Optional[str]:
    try:
        from importlib.metadata import version

        return version("fmri-toolkit-agent")
    except Exception:
        return None


def _load_visual_payload(qc_dir: Path) -> Dict[str, Any]:
    path = qc_dir / "preprocessing_visual_qc.json"
    if not path.exists():
        raise FileNotFoundError(
            f"missing visual QC payload; run build-qc-report first: {path}"
        )
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def _motion_corrected_path(preproc_dir: Path, subject: str, session: str, run: str) -> Path:
    return preproc_dir / subject / session / f"run-{run}" / "f_skip_stc_mc.nii.gz"


def judge_session(
    config: Any,
    *,
    runs: Optional[Sequence[str]] = None,
    skip_visual: bool = False,
    force: bool = False,
    thresholds: Optional[Mapping[str, float]] = None,
    visual_agent: Optional[VisualAgent] = None,
    min_anomaly_group_size: int = 5,
    anomaly_z_threshold: float = ANOMALY_Z_THRESHOLD,
) -> JudgeSummary:
    """Judge every configured run of one session and persist QCRecords."""

    selection = config.data["selection"]
    subject = selection["subjects"][0]
    session = selection["sessions"][0]
    run_labels = list(runs) if runs else list(selection["runs"])
    outputs = config.data["outputs"]
    qc_dir = Path(outputs["qc_dir"]).expanduser().resolve()
    preproc_dir = Path(outputs["preproc_dir"]).expanduser().resolve()

    effective_thresholds = dict(DEFAULT_THRESHOLDS)
    if thresholds:
        effective_thresholds.update(
            {name: float(value) for name, value in thresholds.items()}
        )

    payload = _load_visual_payload(qc_dir)
    stored_runs = payload.get("runs", {})

    output_dir = qc_dir / JUDGE_DIRNAME
    output_dir.mkdir(parents=True, exist_ok=True)

    provenance_base = {
        "fmri_toolkit_version": _package_version(),
        "git_commit": _git_commit(),
        "thresholds": dict(effective_thresholds),
        "anomaly_z_threshold": float(anomaly_z_threshold),
        "min_anomaly_group_size": int(min_anomaly_group_size),
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "model": getattr(visual_agent, "model_name", None),
    }

    # First pass: collect quantitative metrics for every run.
    quantitative: Dict[str, Dict[str, Any]] = {}
    source_digests: Dict[str, Any] = {}
    structural_notes: Dict[str, List[str]] = {}
    for run in run_labels:
        entry = stored_runs.get(run)
        notes: List[str] = []
        metrics: Dict[str, Any] = {}
        if isinstance(entry, Mapping):
            motion = entry.get("motion", {})
            metrics.update(
                {
                    "mean_fd_mm": motion.get("mean_fd_mm"),
                    "fd_above_reference_percent": motion.get(
                        "fd_above_reference_percent"
                    ),
                    "n_volumes": motion.get("n_volumes"),
                }
            )
        else:
            notes.append("run absent from preprocessing_visual_qc.json")
            metrics.update(
                {
                    "mean_fd_mm": None,
                    "fd_above_reference_percent": None,
                }
            )
        mc_path = _motion_corrected_path(preproc_dir, subject, session, run)
        source_digests[run] = {"path": str(mc_path),
                               "sha256": file_digest(mc_path) if mc_path.is_file() else None}
        if mc_path.exists():
            try:
                _, _, dvars_metrics = compute_standardized_dvars(mc_path)
                metrics["stddvars_above_threshold_percent"] = dvars_metrics[
                    "stddvars_above_threshold_percent"
                ]
                metrics["median_std_dvars"] = dvars_metrics["median_std_dvars"]
                metrics["max_std_dvars"] = dvars_metrics["max_std_dvars"]
                metrics["dvars_source"] = str(mc_path)
            except ValueError as error:
                notes.append(f"stdDVARS computation failed: {error}")
                metrics.setdefault("stddvars_above_threshold_percent", None)
        else:
            notes.append(f"motion-corrected BOLD missing: {mc_path}")
            metrics["stddvars_above_threshold_percent"] = None
        quantitative[run] = metrics
        structural_notes[run] = notes

    # Relative anomaly detection across the session.
    anomalies = detect_session_anomalies(
        quantitative,
        min_group_size=min_anomaly_group_size,
        z_threshold=float(anomaly_z_threshold),
    )

    from ..agents import qc_prompt

    checkpoints = list(getattr(visual_agent, "checkpoints", qc_prompt.CHECKPOINTS))
    registration_view = getattr(visual_agent, "registration_view", "mosaic")
    identity_method = getattr(visual_agent, "cache_identity", None)
    agent_identity = identity_method() if callable(identity_method) else None
    cacheable = skip_visual or (agent_identity is not None and
                               agent_identity.get("model") != "codex-exec-default")
    implementation = source_identity()
    records: List[QCRecord] = []
    for run in run_labels:
        record_path = output_dir / f"run-{run}.json"
        previous = QCRecord.load(record_path) if record_path.exists() else None
        evidence, frozen_dir = freeze_evidence(
            output_dir, qc_dir / "reportlets" / subject / session, run, checkpoints,
            registration_view=registration_view
        )
        evidence_id = fingerprint({
            "checkpoints": {key: value["evidence_id"] for key, value in evidence.items()},
            "metrics": quantitative[run], "source": source_digests[run],
        })
        decision_inputs = {
            "subject": subject, "session": session, "run": run,
            "run_selection": run_labels, "quantitative": quantitative,
            "sources": source_digests, "visual_payload": payload,
            "evidence_id": evidence_id, "skip_visual": skip_visual,
            "agent": agent_identity, "thresholds": effective_thresholds,
            "anomaly_z_threshold": anomaly_z_threshold,
            "min_anomaly_group_size": min_anomaly_group_size,
            "implementation": implementation,
            "prompts": {checkpoint: qc_prompt.build_flat_prompt(
                checkpoint, subject=subject, session=session, run=run,
                metrics=quantitative[run], registration_view=registration_view
            ) for checkpoint in checkpoints},
        }
        decision_id = fingerprint(decision_inputs)
        reusable = previous is not None and previous.provenance.get("decision_id") == decision_id
        if reusable and not skip_visual:
            reusable = bool(previous.visual) and all(
                finding.verdict.value not in ("ERROR", "NOT_AVAILABLE")
                for finding in previous.visual
            )
        if not force and cacheable and reusable:
            refresh_compatibility(previous, read_events(output_dir))
            records.append(previous)
            continue
        inputs_path = output_dir / "inputs" / f"{decision_id}.json"
        write_once(inputs_path, json.dumps(decision_inputs, indent=2,
                                          ensure_ascii=False).encode("utf-8"))

        metrics = quantitative[run]
        anomaly_result = anomalies[run]
        flags = {
            name: item.flagged for name, item in anomaly_result.metrics.items()
        }
        anomaly_block: Dict[str, Any] = {
            "group_size": anomaly_result.group_size,
            "flags": flags,
            "metrics": {
                name: item.to_dict()
                for name, item in anomaly_result.metrics.items()
            },
        }
        skipped = anomaly_result.skipped_reason
        if skipped:
            anomaly_block["skipped_reason"] = skipped

        findings: List[VisualFinding] = []
        if not skip_visual and visual_agent is not None:
            context = {
                "subject": subject,
                "session": session,
                "run": run,
                "qc_dir": qc_dir,
                "metrics": metrics,
                "reportlet_dir": frozen_dir,
                "force": force,
            }
            findings = list(visual_agent(context))

        verdict, reasons = decide_verdict(
            metrics=metrics,
            anomaly_flags=flags,
            visual_findings=findings,
            thresholds=effective_thresholds,
            visual_requested=not skip_visual,
        )
        for note in structural_notes[run]:
            if "missing" in note and "BOLD" in note:
                reasons.append(note)

        provenance = dict(provenance_base)
        provenance["visual_payload_generated_at"] = payload.get("generated_at")
        provenance.update(evidence=evidence, evidence_id=evidence_id,
                          decision_id=decision_id, implementation=implementation,
                          inputs_snapshot=str(inputs_path.relative_to(output_dir)),
                          agent_settings=agent_identity)

        record = QCRecord(
            subject=subject,
            session=session,
            run=run,
            metrics=metrics,
            anomaly=anomaly_block,
            visual=findings,
            verdict=verdict,
            reasons=reasons,
            thresholds=dict(effective_thresholds),
            provenance=provenance,
        )
        if previous is not None:
            old_bytes = record_path.read_bytes()
            history_id = fingerprint(previous.to_dict())
            write_once(output_dir / "history" / f"run-{run}-{history_id}.json", old_bytes)
            migrate_legacy(output_dir, [previous])
            if previous.provenance.get("evidence_id") == evidence_id:
                record.human_label = previous.human_label
                record.human_reviewer = previous.human_reviewer
                record.human_note = previous.human_note
                record.human_timestamp_utc = previous.human_timestamp_utc
        refresh_compatibility(record, read_events(output_dir))
        record.save(record_path)
        records.append(record)

    summary = JudgeSummary(
        subject=subject,
        session=session,
        records=records,
        output_dir=output_dir,
    )
    summary.write_summary_csv()
    return summary
