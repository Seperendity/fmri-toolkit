"""Append-only, transactionally stored human QC annotation events.

SQLite is authoritative; legacy QCRecord human_* fields are compatibility views.
An opinion belongs to one evidence version and one checkpoint, never implicitly
transferred to new images or another checkpoint.
"""

from __future__ import annotations

import json
import sqlite3
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence

from .evidence import fingerprint

DATABASE_NAME = "annotations.sqlite"


def read_events(output_dir: Path) -> List[Dict[str, Any]]:
    path = output_dir / DATABASE_NAME
    if not path.exists():
        return []
    connection = sqlite3.connect(str(path), timeout=30)
    try:
        return [json.loads(row[0]) for row in connection.execute(
            "SELECT payload FROM annotation_events ORDER BY sequence"
        )]
    finally:
        connection.close()


def _case(event: Dict[str, Any]) -> tuple:
    return tuple(event.get(key) for key in
                 ("subject", "session", "run", "checkpoint", "evidence_id"))


def append_events(output_dir: Path, entries: Sequence[Dict[str, Any]],
                  legacy_records: Sequence[Any] = ()) -> List[Dict[str, Any]]:
    output_dir.mkdir(parents=True, exist_ok=True)
    connection = sqlite3.connect(str(output_dir / DATABASE_NAME), timeout=30)
    try:
        connection.execute("""CREATE TABLE IF NOT EXISTS annotation_events (
            sequence INTEGER PRIMARY KEY AUTOINCREMENT,
            event_id TEXT NOT NULL UNIQUE,
            payload TEXT NOT NULL
        )""")
        connection.execute("BEGIN IMMEDIATE")
        history = [json.loads(row[0]) for row in connection.execute(
            "SELECT payload FROM annotation_events ORDER BY sequence"
        )]
        pending = []
        for record in legacy_records:
            if not record.human_label:
                continue
            if any(event["subject"] == record.subject and
                   event["session"] == record.session and event["run"] == record.run and
                   event["checkpoint"] == "run" for event in history):
                continue
            event = {
                "subject": record.subject, "session": record.session, "run": record.run,
                "checkpoint": "run", "evidence_id": record.provenance.get("evidence_id"),
                "reviewer": record.human_reviewer or "legacy-unknown",
                "label": record.human_label, "note": record.human_note,
                "timestamp_utc": record.human_timestamp_utc,
                "kind": "legacy", "rubric_version": None,
                "model_visible": None, "supersedes": None, "based_on": [],
            }
            event["event_id"] = "legacy-" + fingerprint(event)
            pending.append(event)
            history.append(event)
        written = []
        for entry in entries:
            event = dict(entry)
            event.setdefault("kind", "annotation")
            event.setdefault("based_on", [])
            event.setdefault("timestamp_utc", datetime.now(timezone.utc).isoformat())
            event["event_id"] = uuid.uuid4().hex
            if event["label"] not in ("pass", "fail", "uncertain"):
                raise ValueError("invalid annotation label")
            if not event["reviewer"].strip():
                raise ValueError("reviewer is required")
            candidates = [item for item in history if _case(item) == _case(event)]
            if event["kind"] == "adjudication":
                latest = {item["reviewer"]: item for item in candidates
                          if item["kind"] == "annotation"}
                references = set(event["based_on"])
                if len(latest) < 2 or references != {item["event_id"] for item in latest.values()}:
                    raise ValueError("adjudication must reference all current opinions from at least two reviewers")
            elif event["kind"] != "annotation":
                raise ValueError("unsupported annotation event kind")
            previous = [item for item in candidates
                        if item["reviewer"] == event["reviewer"] and
                        item["kind"] == event["kind"]]
            event["supersedes"] = previous[-1]["event_id"] if previous else None
            history.append(event)
            pending.append(event)
            written.append(event)
        for event in pending:
            connection.execute(
                "INSERT INTO annotation_events(event_id, payload) VALUES (?, ?)",
                (event["event_id"], json.dumps(event, ensure_ascii=False)),
            )
        connection.commit()
        return written
    except Exception:
        connection.rollback()
        raise
    finally:
        connection.close()


def migrate_legacy(output_dir: Path, records: Sequence[Any]) -> None:
    if any(record.human_label for record in records):
        append_events(output_dir, [], legacy_records=records)


def matching_events(events: Sequence[Dict[str, Any]], record: Any,
                    checkpoint: str, evidence_id: str) -> List[Dict[str, Any]]:
    key = (record.subject, record.session, record.run, checkpoint, evidence_id)
    return [event for event in events if _case(event) == key]


def reference_label(events: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    """Resolve already case-filtered opinions; disagreements remain unresolved."""
    if len({_case(event) for event in events}) > 1:
        raise ValueError("reference labels require one case, checkpoint, and evidence version")
    latest = {event["reviewer"]: event for event in events
              if event["kind"] in ("annotation", "legacy")}
    ids = {event["event_id"] for event in latest.values()}
    adjudications = [event for event in events if event["kind"] == "adjudication"
                     and set(event["based_on"]) == ids]
    if adjudications:
        event = adjudications[-1]
        return {"label": event["label"], "basis": "adjudication",
                "event_ids": [event["event_id"]]}
    labels = {event["label"] for event in latest.values()}
    if not labels:
        return {"label": None, "basis": "unlabeled", "event_ids": []}
    if len(labels) != 1 or "uncertain" in labels:
        return {"label": "uncertain", "basis": "unresolved", "event_ids": sorted(ids)}
    return {"label": next(iter(labels)),
            "basis": "single_rater_exploratory" if len(latest) == 1 else "consensus",
            "event_ids": sorted(ids)}


def refresh_compatibility(record: Any, events: Sequence[Dict[str, Any]]) -> None:
    """Run-level latest opinion for old consumers; never a consensus label."""
    run_events = [event for event in events if
                  (event["subject"], event["session"], event["run"], event["checkpoint"]) ==
                  (record.subject, record.session, record.run, "run")]
    if not run_events:
        return
    current = [event for event in run_events
               if event["evidence_id"] == record.provenance.get("evidence_id")]
    event = current[-1] if current else {}
    record.human_label = event.get("label")
    record.human_reviewer = event.get("reviewer")
    record.human_note = event.get("note")
    record.human_timestamp_utc = event.get("timestamp_utc")
