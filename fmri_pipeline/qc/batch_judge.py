"""Batch-level QC judging and the cross-session dashboard.

Extends the per-session ``qc-judge`` loop to a whole ``batch.yaml``:
every selected session is judged with its own pipeline configuration
(thresholds, anomaly settings, and visual-agent options come from that
session's ``qc_judge`` section), per-run QCRecords stay inside each
session-private ``qc/qc_judge`` directory, and one aggregate JSON report
plus a self-contained HTML dashboard are written next to the batch
manifest.

Sessions whose visual QC payload does not exist yet are reported as
``skipped`` instead of failing the batch: incremental judging while later
sessions are still preprocessing is the expected workflow. Any other
error marks the session ``failed`` and the batch report invalid.
"""

from __future__ import annotations

import html
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from ..batch import load_batch
from ..config import PipelineConfig
from .decision import QCRecord, Verdict
from .judge import judge_session

BATCH_REPORT_BASENAME = "batch_qc_judge.json"
DASHBOARD_BASENAME = "batch_qc_dashboard.html"

_VERDICT_RANK = {Verdict.FAIL: 0, Verdict.REVIEW: 1, Verdict.PASS: 2}

_BADGE_COLOR = {
    "PASS": "#1b7f3b",
    "REVIEW": "#b8860b",
    "FAIL": "#c0392b",
}


def _qc_judge_section(config: PipelineConfig) -> Dict[str, Any]:
    return dict(config.data.get("qc_judge", {}) or {})


def _session_rows(session: str, records: Sequence[QCRecord]) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    for record in records:
        flags = [
            name
            for name, flagged in record.anomaly.get("flags", {}).items()
            if flagged
        ]
        rows.append(
            {
                "session": session,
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
                "human_label": record.human_label or "",
                "reasons": " | ".join(record.reasons),
            }
        )
    return rows


def _resolve_session_links(
    batch_dir: Path, results: Sequence[Mapping[str, Any]]
) -> Dict[str, str]:
    """Map each judged session to its closest existing review entry point."""

    links: Dict[str, str] = {}
    for result in results:
        if result.get("status") != "judged":
            continue
        records_dir = Path(str(result["records_dir"]))
        candidates = (
            records_dir / "human_review.html",
            records_dir,
        )
        for candidate in candidates:
            if candidate.exists():
                links[str(result["session"])] = os.path.relpath(
                    candidate, batch_dir
                )
                break
    return links


def judge_batch(
    batch: Path,
    *,
    sessions: Optional[Sequence[str]] = None,
    skip_visual: bool = False,
    force_visual: bool = False,
    force: bool = False,
) -> Dict[str, Any]:
    """Judge every selected session of one batch with its own config.

    Returns the report payload (also persisted next to the batch manifest).
    Session selection uses normalized ``ses-XX`` labels; ``None`` selects
    every session in the batch. Visual judging is resolved per session from
    its own ``qc_judge.visual`` section; ``skip_visual`` disables it for all
    sessions and ``force_visual`` enables it even when not configured.
    """

    batch_path = Path(batch).expanduser().resolve()
    payload = load_batch(batch_path)
    subject = str(payload["subject"])
    chronological = [str(item["session"]) for item in payload["sessions"]]
    if sessions is None:
        requested = list(chronological)
    else:
        requested_set = set(sessions)
        unknown = sorted(requested_set.difference(chronological))
        if unknown:
            raise ValueError(
                "requested sessions are absent from the batch: "
                + ", ".join(unknown)
            )
        requested = [s for s in chronological if s in requested_set]
        if not requested:
            raise ValueError("at least one batch session must be selected")

    items = {str(item["session"]): item for item in payload["sessions"]}
    # One agent instance per distinct visual configuration so that
    # session-level checkpoints (t1_extraction on shared anatomy) are
    # judged once and reused across sessions via the content cache.
    visual_agents: Dict[str, Any] = {}

    def agent_for(visual_config: Mapping[str, Any]) -> Any:
        from ..agents.qc_agent import build_visual_agent_from_config

        key = json.dumps(dict(visual_config), sort_keys=True)
        if key not in visual_agents:
            visual_agents[key] = build_visual_agent_from_config(visual_config)
        return visual_agents[key]

    results: List[Dict[str, Any]] = []
    run_rows: List[Dict[str, Any]] = []
    for session in requested:
        item = items[session]
        try:
            config = PipelineConfig.from_file(Path(str(item["config"])))
            if config.data["selection"]["subjects"][0] != subject:
                raise ValueError(
                    f"batch session {session} points to a config for a "
                    "different subject"
                )
            if config.data["selection"]["sessions"][0] != session:
                raise ValueError(
                    f"batch session {session} points to a config for "
                    f"{config.data['selection']['sessions'][0]}"
                )
            expected_runs = [str(run) for run in item["runs"]]
            if config.data["selection"]["runs"] != expected_runs:
                raise ValueError(
                    f"batch/config run selection drift for {session}: "
                    f"{item['runs']} != {config.data['selection']['runs']}"
                )

            qc_dir = (
                Path(config.data["outputs"]["qc_dir"]).expanduser().resolve()
            )
            if not (qc_dir / "preprocessing_visual_qc.json").exists():
                results.append(
                    {
                        "session": session,
                        "status": "skipped",
                        "reason": (
                            "missing preprocessing_visual_qc.json; "
                            "run build-qc-report first"
                        ),
                    }
                )
                continue

            section = _qc_judge_section(config)
            visual_config = dict(section.get("visual", {}) or {})
            session_skip_visual = skip_visual or not (
                bool(visual_config.get("enabled")) or force_visual
            )
            summary = judge_session(
                config,
                skip_visual=session_skip_visual,
                force=force,
                thresholds=section.get("thresholds") or None,
                visual_agent=(
                    None if session_skip_visual else agent_for(visual_config)
                ),
                min_anomaly_group_size=int(
                    section.get("min_anomaly_group_size", 5)
                ),
                anomaly_z_threshold=float(
                    section.get("anomaly_z_threshold", 3.0)
                ),
            )
            run_rows.extend(_session_rows(session, summary.records))
            results.append(
                {
                    "session": session,
                    "status": "judged",
                    "verdicts": summary.counts(),
                    "records_dir": str(summary.output_dir),
                    "summary_csv": str(
                        summary.output_dir / "qc_judge_summary.csv"
                    ),
                }
            )
        except Exception as error:  # noqa: BLE001 - reported per session
            results.append(
                {
                    "session": session,
                    "status": "failed",
                    "error": str(error),
                }
            )

    valid = not any(result["status"] == "failed" for result in results)
    links = _resolve_session_links(batch_path.parent, results)
    dashboard_path = write_batch_dashboard(batch_path, run_rows, links)
    report = {
        "schema_version": 1,
        "batch": str(batch_path),
        "subject": subject,
        "requested_sessions": requested,
        "results": results,
        "review_links": links,
        "runs": run_rows,
        "valid": valid,
        "dashboard_html": str(dashboard_path),
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    report_path = batch_path.with_name(BATCH_REPORT_BASENAME)
    temporary = report_path.with_suffix(report_path.suffix + ".tmp")
    temporary.write_text(
        json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    temporary.replace(report_path)
    report["report_json"] = str(report_path)
    return report


def render_batch_dashboard_html(
    rows: Sequence[Mapping[str, Any]],
    *,
    links: Optional[Mapping[str, str]] = None,
) -> str:
    """Render the self-contained cross-session triage table.

    Rows are ordered FAIL first, then REVIEW, then PASS; each session name
    links to that session's human-review page when one exists.
    """

    links = dict(links or {})
    counts: Dict[str, int] = {"PASS": 0, "REVIEW": 0, "FAIL": 0}
    labeled = 0
    for row in rows:
        verdict = str(row["verdict"])
        counts[verdict] = counts.get(verdict, 0) + 1
        if row.get("human_label"):
            labeled += 1
    ordered = sorted(
        rows,
        key=lambda row: (
            _VERDICT_RANK.get(Verdict(str(row["verdict"])), 3),
            str(row["session"]),
            str(row["run"]),
        ),
    )
    body_rows: List[str] = []
    linked_sessions = set()
    for row in ordered:
        session = str(row["session"])
        color = _BADGE_COLOR.get(str(row["verdict"]), "#555555")
        session_cell = html.escape(session)
        if session in links and session not in linked_sessions:
            linked_sessions.add(session)
            session_cell = (
                f'<a href="{html.escape(links[session])}">{session_cell}</a>'
            )
        reasons = str(row.get("reasons") or "")
        first_reason = reasons.split(" | ")[0] if reasons else ""
        human = str(row.get("human_label") or "")
        human_cell = (
            f'<span class="human yes">{html.escape(human)}</span>'
            if human
            else '<span class="human">unlabeled</span>'
        )
        body_rows.append(
            f"<tr class=\"row-{row['verdict'].lower()}\">"
            f"<td>{session_cell}</td>"
            f"<td>run {html.escape(str(row['run']))}</td>"
            f"<td><span class=\"pill\" style=\"background:{color}\">"
            f"{row['verdict']}</span></td>"
            f"<td>{_fmt_number(row.get('mean_fd_mm'))}</td>"
            f"<td>{_fmt_number(row.get('fd_above_reference_percent'), 2)}</td>"
            f"<td>{_fmt_number(row.get('stddvars_above_threshold_percent'), 2)}</td>"
            f"<td>{html.escape(str(row.get('anomaly_flags') or ''))}</td>"
            f"<td>{html.escape(str(row.get('visual_verdicts') or ''))}</td>"
            f"<td>{human_cell}</td>"
            f"<td class=\"reason\">{html.escape(first_reason)}</td>"
            "</tr>"
        )
    if not body_rows:
        body_rows.append(
            "<tr><td colspan=\"10\" class=\"empty\">no judged runs yet</td></tr>"
        )
    summary_line = ", ".join(
        f"{counts[name]} {name}" for name in ("FAIL", "REVIEW", "PASS")
        if counts.get(name)
    ) or "no runs"
    progress = f"{labeled}/{len(rows)} labeled"
    generated = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Batch QC dashboard</title>
<style>
body{{font-family:-apple-system,'Segoe UI',sans-serif;margin:0;background:#f5f6f8;color:#222}}
header.page{{background:#1a2733;color:#fff;padding:1.2rem 1.6rem}}
header.page h1{{margin:0;font-size:1.25rem}}
header.page p{{margin:.35rem 0 0;color:#b8c4cf;font-size:.9rem}}
table{{border-collapse:collapse;width:calc(100% - 3.2rem);margin:1rem 1.6rem;
 background:#fff;border-radius:10px;box-shadow:0 1px 3px rgba(0,0,0,.12);
 overflow:hidden;font-size:.85rem}}
th{{background:#eef1f4;text-align:left;padding:.5rem .7rem;font-size:.75rem;
 text-transform:uppercase;letter-spacing:.04em;color:#556}}
td{{padding:.45rem .7rem;border-bottom:1px solid #f0f0f0;vertical-align:top}}
tr.row-fail td{{background:#fdf3f2}}
tr.row-review td{{background:#fdfaf1}}
.pill{{color:#fff;border-radius:999px;padding:.15rem .65rem;font-size:.72rem;
 font-weight:600;letter-spacing:.03em;white-space:nowrap}}
.human{{font-size:.75rem;color:#999}}
.human.yes{{color:#1b7f3b;font-weight:600}}
.reason{{color:#666;max-width:340px}}
.empty{{text-align:center;color:#888;padding:1.4rem}}
a{{color:#20536b}}
</style></head><body>
<header class="page"><h1>Batch QC dashboard</h1>
<p>{summary_line} &middot; {progress} &middot; order: FAIL first, then REVIEW &middot;
generated {generated}</p>
</header>
<table>
<thead><tr><th>Session</th><th>Run</th><th>Verdict</th>
<th>mean FD (mm)</th><th>FD&gt;0.5mm %</th><th>stdDVARS&gt;1.5 %</th>
<th>Anomalies</th><th>Visual</th><th>Human</th><th>First reason</th></tr></thead>
<tbody>
{chr(10).join(body_rows)}
</tbody></table>
</body></html>"""


def _fmt_number(value: Any, digits: int = 3) -> str:
    if isinstance(value, (int, float)):
        return f"{float(value):.{digits}f}"
    return "&ndash;"


def write_batch_dashboard(
    batch_path: Path,
    rows: Sequence[Mapping[str, Any]],
    links: Optional[Mapping[str, str]] = None,
) -> Path:
    """Write the dashboard next to ``batch.yaml`` and return its path."""

    destination = (
        Path(batch_path).expanduser().resolve().with_name(DASHBOARD_BASENAME)
    )
    destination.write_text(
        render_batch_dashboard_html(list(rows), links=links), encoding="utf-8"
    )
    return destination


__all__ = [
    "BATCH_REPORT_BASENAME",
    "DASHBOARD_BASENAME",
    "judge_batch",
    "render_batch_dashboard_html",
    "write_batch_dashboard",
]
