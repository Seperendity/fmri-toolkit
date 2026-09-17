"""Content-addressed evidence and reproducible QC input identities."""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from io import BytesIO
from pathlib import Path
from typing import Any, Dict, Mapping, Sequence

from PIL import Image


def fingerprint(value: Any) -> str:
    encoded = json.dumps(value, sort_keys=True, ensure_ascii=False,
                         separators=(",", ":"), default=str).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def file_digest(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_identity() -> Dict[str, str]:
    """Include local uncommitted changes in the implementation identity."""
    package = Path(__file__).resolve().parent.parent
    paths = sorted((package / "qc").glob("*.py"))
    paths.extend(sorted((package / "agents").glob("qc_*.py")))
    return {str(path.relative_to(package)): file_digest(path) for path in paths}


def _bytes_problem(data: bytes) -> str:
    try:
        with Image.open(BytesIO(data)) as image:
            if image.format != "PNG":
                return "not a PNG image"
            image.load()
    except (OSError, ValueError, Image.DecompressionBombError) as error:
        return f"unreadable image: {error}"
    return ""


def image_problem(path: Path) -> str:
    try:
        return _bytes_problem(path.read_bytes())
    except OSError as error:
        return f"unreadable image: {error}"


def write_once(path: Path, data: bytes) -> None:
    """Publish a complete immutable blob; concurrent writers never see a prefix."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"QC evidence snapshot was modified: {path}")
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
        handle.write(data)
    try:
        try:
            os.link(temporary, path)
        except FileExistsError:
            if path.read_bytes() != data:
                raise ValueError(f"QC evidence snapshot was modified: {path}")
    finally:
        temporary.unlink(missing_ok=True)


def freeze_evidence(output_dir: Path, reportlet_dir: Path, run: str,
                    checkpoints: Sequence[str], *, registration_view: str = "mosaic") -> tuple:
    """Freeze images/rubrics before inference, including evidence failure states."""
    from ..agents import qc_prompt

    manifests: Dict[str, Any] = {}
    contents: Dict[str, bytes] = {}
    for checkpoint in checkpoints:
        rubric = qc_prompt.checkpoint_rubric(checkpoint, registration_view)
        images = []
        paths = qc_prompt.required_checkpoint_images(checkpoint, reportlet_dir, run, registration_view)
        for path in paths:
            try:
                data = path.read_bytes()
                problem = _bytes_problem(data)
            except OSError as error:
                data, problem = None, f"unreadable image: {error}"
            if data is not None:
                contents[path.name] = data
            images.append({"name": path.name,
                           "sha256": hashlib.sha256(data).hexdigest() if data is not None else None,
                           "problem": problem})
        identity = {"rubric": rubric,
                    "images": [{"sha256": item["sha256"],
                                "available": not bool(item["problem"])} for item in images]}
        manifests[checkpoint] = {
            "evidence_id": fingerprint(identity), "rubric": rubric,
            "rubric_version": fingerprint(rubric), "images": images,
            "complete": all(not item["problem"] for item in images),
        }
    bundle_id = fingerprint(manifests)
    directory = output_dir / "evidence" / bundle_id
    for name, data in contents.items():
        write_once(directory / name, data)
    for manifest in manifests.values():
        manifest["snapshot_dir"] = str(directory.relative_to(output_dir))
    write_once(directory / "manifest.json",
               json.dumps(manifests, indent=2, ensure_ascii=False).encode("utf-8"))
    return manifests, directory


def verified_snapshot(output_dir: Path, manifest: Mapping[str, Any]) -> list:
    """Never substitute mutable reportlets for the recorded frozen evidence."""
    identity = {"rubric": manifest["rubric"],
                "images": [{"sha256": item["sha256"],
                            "available": not bool(item["problem"])} for item in manifest["images"]]}
    if (fingerprint(identity) != manifest["evidence_id"] or
            fingerprint(manifest["rubric"]) != manifest["rubric_version"] or
            all(not item["problem"] for item in manifest["images"]) != manifest["complete"]):
        raise ValueError("QC evidence manifest was modified")
    directory = (output_dir / manifest["snapshot_dir"]).resolve()
    if output_dir.resolve() not in directory.parents:
        raise ValueError("evidence snapshot must be inside the QC output directory")
    paths = []
    for item in manifest["images"]:
        path = directory / item["name"]
        if path.parent != directory:
            raise ValueError("invalid evidence image name")
        if item["sha256"] is None:
            continue
        if not path.is_file() or file_digest(path) != item["sha256"]:
            raise ValueError(f"QC evidence snapshot missing or modified: {path}")
        paths.append(path)
    return paths
