"""Human review loop: labeling, review page generation, benchmark export.

The automated judge only screens runs; this module closes the loop:

- :func:`label_run` appends version-bound human annotation events;
- :func:`write_review_html` renders a self-contained HTML page listing the
  runs that need attention (FAIL first, then REVIEW), with metrics,
  agent findings, and embedded QC images;
- :func:`export_records_csv` flattens all records into one CSV for
  benchmark analyses (detection rate, false-PASS rate, agreement).
"""

from __future__ import annotations

import base64
import csv
import html
import json
import shlex
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from .decision import QCRecord, Verdict
from .annotations import (append_events, migrate_legacy, read_events, refresh_compatibility)
from .evidence import fingerprint, verified_snapshot
from .judge import JUDGE_DIRNAME

ALLOWED_LABELS = ("pass", "fail", "uncertain")

_VERDICT_ORDER = {Verdict.FAIL: 0, Verdict.REVIEW: 1, Verdict.PASS: 2}

_BADGE = {
    "PASS": "#1b7f3b",
    "REVIEW": "#b8860b",
    "FAIL": "#c0392b",
}


def _judge_dir(config: Any) -> Path:
    qc_dir = Path(config.data["outputs"]["qc_dir"]).expanduser().resolve()
    return qc_dir / JUDGE_DIRNAME


def load_records(config: Any) -> List[QCRecord]:
    judge_dir = _judge_dir(config)
    if not judge_dir.exists():
        raise FileNotFoundError(
            f"no QC records found; run fmri-agent qc-judge first: {judge_dir}"
        )
    records = []
    events = read_events(judge_dir)
    for path in sorted(judge_dir.glob("run-*.json")):
        record = QCRecord.load(path)
        refresh_compatibility(record, events)
        records.append(record)
    return records


def label_runs(
    config: Any,
    *,
    runs: Sequence[str],
    label: str,
    reviewer: str,
    note: Optional[str] = None,
    checkpoint: Optional[str] = None,
    evidence_id: Optional[str] = None,
    adjudicate: bool = False,
    based_on: Sequence[str] = (),
    model_visible: Optional[bool] = None,
) -> List[QCRecord]:
    """Commit one annotation batch atomically; run JSON fields are compatibility views.

    Every run's record must exist before anything is written; otherwise the
    call raises without modifying any record. All labeled runs share one
    timestamp marking when this labeling decision was made.
    """

    from ..agents.qc_prompt import CHECKPOINTS

    if checkpoint is not None and checkpoint not in CHECKPOINTS:
        raise ValueError("unsupported QC checkpoint")
    if checkpoint is not None and not evidence_id:
        raise ValueError("checkpoint labels require --evidence-id from the review page")
    if adjudicate and checkpoint is None:
        raise ValueError("adjudication requires a checkpoint and evidence ID")
    if based_on and not adjudicate:
        raise ValueError("--based-on requires --adjudicate")
    normalized = label.strip().lower()
    if normalized not in ALLOWED_LABELS:
        raise ValueError(
            f"label must be one of {', '.join(ALLOWED_LABELS)}; got {label!r}"
        )
    if not reviewer.strip():
        raise ValueError("reviewer name is required for provenance")
    ordered: List[str] = []
    for token in runs:
        run = str(token).strip()
        if not run:
            raise ValueError("run labels must be non-empty")
        if run not in ordered:
            ordered.append(run)
    if not ordered:
        raise ValueError("at least one run must be labeled")
    judge_dir = _judge_dir(config)
    record_paths: Dict[str, Path] = {}
    missing = []
    for run in ordered:
        record_path = judge_dir / f"run-{run}.json"
        if record_path.exists():
            record_paths[run] = record_path
        else:
            missing.append(run)
    if missing:
        raise FileNotFoundError(
            "no QC records for run(s) "
            + ", ".join(missing)
            + f"; judged records live under {judge_dir}"
        )
    timestamp = datetime.now(timezone.utc).isoformat()
    records = [QCRecord.load(record_paths[run]) for run in ordered]
    entries = []
    for record in records:
        manifest = record.provenance.get("evidence", {}).get(checkpoint, {})
        current_id = (manifest.get("evidence_id") if checkpoint else
                      record.provenance.get("evidence_id"))
        if evidence_id is not None and current_id != evidence_id:
            raise ValueError(f"stale evidence ID for run {record.run}; regenerate the review page")
        if checkpoint:
            verified_snapshot(judge_dir, manifest)
            if not manifest.get("complete") and normalized != "uncertain":
                raise ValueError("incomplete evidence can only receive an uncertain annotation")
        entries.append({
            "subject": record.subject, "session": record.session, "run": record.run,
            "checkpoint": checkpoint or "run", "evidence_id": current_id,
            "rubric_version": manifest.get("rubric_version"), "label": normalized,
            "reviewer": reviewer.strip(), "note": note.strip() if note else None,
            "timestamp_utc": timestamp, "model_visible": model_visible,
            "kind": "adjudication" if adjudicate else "annotation",
            "based_on": list(based_on),
        })
    # Validate all cases before committing one authoritative batch transaction.
    append_events(judge_dir, entries, legacy_records=records)
    if checkpoint is None:
        events = read_events(judge_dir)
        for record in records:
            refresh_compatibility(record, events)
            record.save(record_paths[record.run])
    return records


def label_run(
    config: Any,
    *,
    run: str,
    label: str,
    reviewer: str,
    note: Optional[str] = None,
    checkpoint: Optional[str] = None,
    evidence_id: Optional[str] = None,
    adjudicate: bool = False,
    based_on: Sequence[str] = (),
    model_visible: Optional[bool] = None,
) -> QCRecord:
    """Append one human opinion, optionally scoped to a visual checkpoint."""

    return label_runs(config, runs=[run], label=label, reviewer=reviewer, note=note,
                      checkpoint=checkpoint, evidence_id=evidence_id,
                      adjudicate=adjudicate, based_on=based_on,
                      model_visible=model_visible)[0]


def export_records_csv(config: Any, output: Optional[Path] = None) -> Path:
    """Flatten every QCRecord into one CSV row per run."""

    records = load_records(config)
    judge_dir = _judge_dir(config)
    destination = Path(output) if output else judge_dir / "qc_export.csv"
    fieldnames = [
        "subject",
        "session",
        "run",
        "verdict",
        "mean_fd_mm",
        "fd_above_reference_percent",
        "stddvars_above_threshold_percent",
        "median_std_dvars",
        "anomaly_flags",
        "visual_verdicts",
        "visual_confidences",
        "reasons",
        "human_label",
        "human_reviewer",
        "human_note",
        "model",
        "git_commit",
        "judged_at",
    ]
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for record in sorted(records, key=lambda item: (item.session, item.run)):
            flags = [
                name
                for name, flagged in record.anomaly.get("flags", {}).items()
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
                    "median_std_dvars": record.metrics.get("median_std_dvars"),
                    "anomaly_flags": ";".join(flags),
                    "visual_verdicts": ";".join(
                        f"{item.checkpoint}:{item.verdict.value}"
                        for item in record.visual
                    ),
                    "visual_confidences": ";".join(
                        f"{item.checkpoint}:{item.confidence}"
                        for item in record.visual
                        if item.confidence is not None
                    ),
                    "reasons": " | ".join(record.reasons),
                    "human_label": record.human_label or "",
                    "human_reviewer": record.human_reviewer or "",
                    "human_note": record.human_note or "",
                    "model": record.provenance.get("model") or "",
                    "git_commit": record.provenance.get("git_commit") or "",
                    "judged_at": record.provenance.get("timestamp_utc") or "",
                }
            )
    return destination


def _embed_image(path: Path) -> Optional[str]:
    if not path.exists():
        return None
    suffix = path.suffix.lower().lstrip(".")
    mime = {"png": "image/png", "svg": "image/svg+xml"}.get(suffix)
    if mime is None:
        return None
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:{mime};base64,{encoded}"


def _record_images(config: Any, record: QCRecord) -> List[Dict[str, str]]:
    evidence = record.provenance.get("evidence", {})
    if evidence:
        rendered = []
        for manifest in evidence.values():
            for path in verified_snapshot(_judge_dir(config), manifest):
                if any(item["name"] == path.name and item["problem"] for item in manifest["images"]):
                    continue
                data_url = _embed_image(path)
                if data_url:
                    rendered.append({"name": path.name, "data_url": data_url})
        return rendered
    reportlet_dir = (
        Path(config.data["outputs"]["qc_dir"]).expanduser().resolve()
        / "reportlets"
        / record.subject
        / record.session
    )
    names: List[str] = []
    for finding in record.visual:
        names.extend(finding.images)
    if not names:
        # Quantitative-only records still show the session-level images.
        names = ["anat-brain-extraction.png"]
        moving = f"run-{record.run}-bold-to-t1-moving.png"
        fixed = f"run-{record.run}-bold-to-t1-fixed.png"
        names.extend([fixed, moving])
    rendered = []
    seen = set()
    for name in names:
        if name in seen:
            continue
        seen.add(name)
        data_url = _embed_image(reportlet_dir / name)
        if data_url:
            rendered.append({"name": name, "data_url": data_url})
    return rendered


def _render_record_section(
    config: Any, record: QCRecord, include_pass: bool
) -> str:
    badge_color = _BADGE.get(record.verdict.value, "#555555")
    human = record.human_label or "unlabeled"
    metric_rows = "".join(
        f"<tr><td>{html.escape(str(name))}</td>"
        f"<td>{html.escape(str(value))}</td></tr>"
        for name, value in sorted(record.metrics.items())
        if value is not None and not isinstance(value, (dict, list))
    )
    findings_html = ""
    for finding in record.visual:
        color = _BADGE.get(finding.verdict.value, "#555555")
        confidence = (
            f"{finding.confidence:.2f}"
            if finding.confidence is not None
            else "n/a"
        )
        findings_html += (
            f'<div class="finding"><span class="pill" '
            f'style="background:{color}">{finding.checkpoint}: '
            f"{finding.verdict.value}</span> "
            f"confidence {confidence}"
            f"<div class=\"reason\">{html.escape(finding.reason or '')}</div></div>"
        )
    reasons_html = "".join(
        f"<li>{html.escape(reason)}</li>" for reason in record.reasons
    ) or "<li>none</li>"
    label_command = (
        f"fmri-agent qc-label --config PIPELINE.yaml --run {record.run} "
        f"--label pass|fail|uncertain --reviewer YOUR_NAME"
    )
    images_html = ""
    for image in _record_images(config, record):
        images_html += (
            f'<figure><img src="{image["data_url"]}" loading="lazy" />'
            f"<figcaption>{html.escape(image['name'])}</figcaption></figure>"
        )
    note_line = (
        f'<p class="note">human note: {html.escape(record.human_note)}</p>'
        if record.human_note
        else ""
    )
    return f"""
<section class="record verdict-{record.verdict.value.lower()}">
  <header>
    <h3>run {html.escape(record.run)}
      <span class="pill" style="background:{badge_color}">{record.verdict.value}</span>
      <span class="human">human: {html.escape(human)}</span>
    </h3>
  </header>
  <div class="columns">
    <div class="col">
      <table class="metrics">{metric_rows}</table>
      <h4>System reasons</h4><ul>{reasons_html}</ul>
      {findings_html}
      {note_line}
      <pre class="cmd">{html.escape(label_command)}</pre>
    </div>
    <div class="col images">{images_html}</div>
  </div>
</section>"""


def write_review_html(
    config: Any, *, include_pass: bool = False, output: Optional[Path] = None,
    blind: bool = False, checkpoint: Optional[str] = None, seed: int = 0,
) -> Path:
    """Render the self-contained human-review page."""

    if blind:
        return write_blind_review_html(config, checkpoint=checkpoint or "bold_to_t1",
                                       output=output, seed=seed)
    if checkpoint is not None:
        raise ValueError("checkpoint-specific pages currently require --blind")

    records = load_records(config)
    if not records:
        raise ValueError("no QC records to render")
    records.sort(key=lambda item: (_VERDICT_ORDER[item.verdict], item.run))
    counts: Dict[str, int] = {}
    labeled = 0
    for record in records:
        counts[record.verdict.value] = counts.get(record.verdict.value, 0) + 1
        if record.human_label:
            labeled += 1
    sections = []
    for record in records:
        if record.verdict is Verdict.PASS and not include_pass:
            continue
        sections.append(_render_record_section(config, record, include_pass))
    subject = records[0].subject
    session = records[0].session
    summary_line = ", ".join(
        f"{counts[name]} {name}" for name in ("PASS", "REVIEW", "FAIL")
        if counts.get(name)
    )
    progress = f"{labeled}/{len(records)} labeled"
    document = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>QC human review - {html.escape(subject)} {html.escape(session)}</title>
<style>
body{{font-family:-apple-system,'Segoe UI',sans-serif;margin:0;background:#f5f6f8;color:#222}}
header.page{{background:#1a2733;color:#fff;padding:1.2rem 1.6rem}}
header.page h1{{margin:0;font-size:1.25rem}}
header.page p{{margin:.35rem 0 0;color:#b8c4cf;font-size:.9rem}}
.record{{background:#fff;margin:1rem 1.6rem;border-radius:10px;
 box-shadow:0 1px 3px rgba(0,0,0,.12);overflow:hidden}}
.record header{{padding:.7rem 1.2rem;border-bottom:1px solid #eee}}
.record h3{{margin:0;font-size:1.05rem;display:flex;gap:.8rem;align-items:center}}
.pill{{color:#fff;border-radius:999px;padding:.15rem .65rem;font-size:.75rem;
 font-weight:600;letter-spacing:.03em}}
.human{{font-size:.8rem;color:#666;font-weight:400}}
.columns{{display:grid;grid-template-columns:minmax(280px,420px) 1fr;gap:1rem;
 padding:1rem 1.2rem}}
@media(max-width:900px){{.columns{{grid-template-columns:1fr}}}}
table.metrics{{border-collapse:collapse;font-size:.82rem;width:100%}}
table.metrics td{{padding:.18rem .5rem;border-bottom:1px solid #f0f0f0}}
table.metrics td:first-child{{color:#666}}
.finding{{margin:.5rem 0;font-size:.85rem}}
.reason{{color:#555;margin-top:.15rem}}
ul{{margin:.3rem 0;padding-left:1.2rem;font-size:.85rem}}
.note{{font-size:.85rem;color:#1b7f3b}}
.cmd{{background:#eef1f4;border-radius:6px;padding:.5rem .7rem;font-size:.72rem;
 overflow-x:auto;white-space:pre-wrap}}
.images{{display:flex;flex-wrap:wrap;gap:.8rem;align-content:flex-start}}
figure{{margin:0;max-width:100%}}
figure img{{max-width:100%;max-height:520px;border:1px solid #ddd;border-radius:6px}}
figcaption{{font-size:.7rem;color:#777;margin-top:.2rem}}
</style></head><body>
<header class="page"><h1>QC human review &mdash; {html.escape(subject)} /
 {html.escape(session)}</h1>
<p>{summary_line} &middot; {progress} &middot; order: FAIL first, then REVIEW</p>
</header>
{''.join(sections)}
</body></html>"""
    destination = Path(output) if output else _judge_dir(config) / "human_review.html"
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    temporary.write_text(document, encoding="utf-8")
    temporary.replace(destination)
    return destination


def review_status(config: Any) -> Dict[str, Any]:
    """Machine-readable overview of pending human work."""

    records = load_records(config)
    pending = [
        {"run": record.run, "verdict": record.verdict.value,
         "reasons": record.reasons}
        for record in records
        if record.verdict is not Verdict.PASS and not record.human_label
    ]
    counts: Dict[str, int] = {}
    for record in records:
        counts[record.verdict.value] = counts.get(record.verdict.value, 0) + 1
    return {
        "total": len(records),
        "verdicts": counts,
        "pending_human_review": pending,
    }


def export_annotations_csv(config: Any, output: Optional[Path] = None) -> Path:
    """Export one row per event, retaining revisions and expert disagreements."""
    records = load_records(config)
    directory = _judge_dir(config)
    migrate_legacy(directory, records)
    events = read_events(directory)
    destination = Path(output) if output else directory / "qc_annotations.csv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    fields = ["event_id", "subject", "session", "run", "checkpoint", "evidence_id",
              "rubric_version", "reviewer", "label", "kind", "timestamp_utc", "note",
              "model_visible", "supersedes", "based_on"]
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for event in events:
            row = {key: event.get(key) for key in fields}
            row["based_on"] = json.dumps(row["based_on"] or [])
            writer.writerow(row)
    return destination


def write_blind_review_html(config: Any, *, checkpoint: str = "bold_to_t1",
                            output: Optional[Path] = None, seed: int = 0) -> Path:
    """A separate rendering path: no model answers even in hidden HTML or order."""
    from ..agents.qc_prompt import CHECKPOINTS

    if checkpoint not in CHECKPOINTS:
        raise ValueError("unsupported QC checkpoint")
    records = load_records(config)
    if not records:
        raise ValueError("no QC records to render")
    records.sort(key=lambda item: fingerprint([seed, item.subject, item.session, item.run]))
    sections = []
    for record in records:
        manifest = record.provenance.get("evidence", {}).get(checkpoint)
        if not manifest:
            raise ValueError("blind review requires frozen evidence; run qc-judge again first")
        images = []
        for path in verified_snapshot(_judge_dir(config), manifest):
            problem = next(item["problem"] for item in manifest["images"] if item["name"] == path.name)
            if not problem:
                images.append(f'<figure><img src="{_embed_image(path)}">'
                              f'<figcaption>{html.escape(path.name)}</figcaption></figure>')
        command = shlex.join([
            "fmri-agent", "qc-label", "--config", str(getattr(config, "source", None) or "PIPELINE.yaml"), "--run", record.run,
            "--checkpoint", checkpoint, "--evidence-id", manifest["evidence_id"],
            "--label", "uncertain", "--reviewer", "YOUR_NAME", "--blind",
        ])
        unavailable = "" if manifest["complete"] else "<p>Required evidence is incomplete; record uncertain.</p>"
        sections.append(
            f'<section><h2>{html.escape(record.subject)} / {html.escape(record.session)} / '
            f'run {html.escape(record.run)}</h2>{unavailable}'
            f'<pre>{html.escape(manifest["rubric"])}</pre>{"".join(images)}'
            '<p>Choose pass, fail, or uncertain and replace the example label below.</p>'
            f'<pre>{html.escape(command)}</pre></section>'
        )
    document = ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
                '<title>Blind checkpoint QC review</title><style>'
                'body{font-family:sans-serif;max-width:1200px;margin:2rem auto;padding:1rem}'
                'section{border-top:1px solid #ccc;padding:1rem 0}'
                'img{max-width:100%}pre{white-space:pre-wrap;overflow-wrap:anywhere}'
                '</style></head><body><h1>Blind checkpoint QC review</h1>'
                f'<p>Checkpoint: {html.escape(checkpoint)}; {len(records)} cases; seed {seed}.</p>'
                + ''.join(sections) + '</body></html>')
    destination = Path(output) if output else _judge_dir(config) / f"human_review_blind_{checkpoint}.html"
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_suffix(destination.suffix + ".tmp")
    temporary.write_text(document, encoding="utf-8")
    temporary.replace(destination)
    return destination
