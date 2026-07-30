"""Content-addressed immutable execution plan helpers."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Mapping, Optional, Union

from .runtime import (
    atomic_write_json,
    canonical_json_hash,
    file_sha256,
    utc_now,
)


class ImmutablePlanError(RuntimeError):
    """Raised when current inputs disagree with an existing frozen plan."""


def file_identity(
    path: Union[Path, str],
    *,
    content_hash: bool = True,
) -> Dict[str, object]:
    candidate = Path(path).expanduser().resolve()
    try:
        stat = candidate.stat()
    except FileNotFoundError:
        return {
            "path": str(candidate),
            "exists": False,
            "size": None,
            "mtime_ns": None,
            "sha256": None,
        }
    if not candidate.is_file():
        raise ValueError(f"planned input is not a file: {candidate}")
    return {
        "path": str(candidate),
        "exists": True,
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "sha256": file_sha256(candidate) if content_hash else None,
    }


def directory_identity(path: Union[Path, str]) -> Dict[str, object]:
    root = Path(path).expanduser().resolve()
    if not root.is_dir():
        return {"path": str(root), "exists": False, "entries": []}
    entries = []
    for candidate in sorted(item for item in root.rglob("*") if item.is_file()):
        stat = candidate.stat()
        entries.append(
            {
                "path": str(candidate.relative_to(root)),
                "size": stat.st_size,
                "mtime_ns": stat.st_mtime_ns,
            }
        )
    return {
        "path": str(root),
        "exists": True,
        "entries": entries,
        "fingerprint": canonical_json_hash(entries),
    }


def implementation_identity(package_root: Optional[Path] = None) -> str:
    root = package_root or Path(__file__).resolve().parent
    files = []
    for path in sorted(root.glob("*.py")):
        files.append(
            {
                "path": path.name,
                "sha256": file_sha256(path),
            }
        )
    return canonical_json_hash(files)


def seal_plan(
    *,
    kind: str,
    content: Mapping[str, object],
    schema_version: int = 1,
) -> Dict[str, object]:
    identity = {
        "schema_version": int(schema_version),
        "kind": str(kind),
        **dict(content),
    }
    return {
        **identity,
        "plan_id": canonical_json_hash(identity),
        "created_at": utc_now(),
    }


def load_plan(path: Union[Path, str]) -> Dict[str, object]:
    plan_path = Path(path).expanduser().resolve()
    with plan_path.open("r", encoding="utf-8") as handle:
        payload = json.load(handle)
    if not isinstance(payload, dict):
        raise ImmutablePlanError(f"plan is not a JSON object: {plan_path}")
    plan_id = payload.get("plan_id")
    identity = {
        key: value
        for key, value in payload.items()
        if key not in {"plan_id", "created_at"}
    }
    expected = canonical_json_hash(identity)
    if plan_id != expected:
        raise ImmutablePlanError(
            f"plan content hash is invalid: expected {expected}, found {plan_id}"
        )
    return payload


def write_or_validate_plan(
    path: Union[Path, str],
    candidate: Mapping[str, object],
) -> Dict[str, object]:
    destination = Path(path).expanduser().resolve()
    if destination.exists():
        existing = load_plan(destination)
        if existing.get("plan_id") != candidate.get("plan_id"):
            raise ImmutablePlanError(
                f"existing plan {existing.get('plan_id')} disagrees with current "
                f"inputs {candidate.get('plan_id')}: {destination}"
            )
        return existing
    atomic_write_json(destination, dict(candidate))
    return load_plan(destination)


def write_versioned_plan(
    path: Union[Path, str],
    candidate: Mapping[str, object],
) -> Dict[str, object]:
    """Preserve a prior mode plan before selecting a different analysis."""
    destination = Path(path).expanduser().resolve()
    if destination.exists():
        existing = load_plan(destination)
        if existing.get("plan_id") == candidate.get("plan_id"):
            return existing
        archive = destination.with_name(
            f"{destination.stem}.{existing['plan_id']}{destination.suffix}"
        )
        if archive.exists():
            archived = load_plan(archive)
            if archived.get("plan_id") != existing.get("plan_id"):
                raise ImmutablePlanError(
                    f"plan archive collision: {archive}"
                )
        else:
            atomic_write_json(archive, existing)
        atomic_write_json(destination, dict(candidate))
        return load_plan(destination)
    atomic_write_json(destination, dict(candidate))
    return load_plan(destination)


def task_signature(plan_id: str, task: Mapping[str, object]) -> str:
    return canonical_json_hash(
        {
            "plan_id": plan_id,
            "task": dict(task),
        }
    )
