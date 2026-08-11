"""Preflight validation for generated batch planning artifacts."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Dict, List, Mapping, Sequence

from .config import PipelineConfig
from .runtime import file_sha256


BATCH_MANIFEST_FIELDS = (
    "session",
    "acquisition_time",
    "time_source",
    "source_dir",
    "runs",
    "has_t1",
    "t1_source",
    "anatomy_source_session",
    "design_path",
    "design_status",
    "config",
)


def batch_manifest_rows(payload: Mapping[str, object]) -> List[Dict[str, str]]:
    """Return the canonical tabular projection of a batch payload."""
    rows = []
    for item in payload["sessions"]:
        row = {
            field: "" if item.get(field) is None else str(item.get(field, ""))
            for field in BATCH_MANIFEST_FIELDS
        }
        row["runs"] = " ".join(str(run) for run in item.get("runs", []))
        row["has_t1"] = str(bool(item.get("has_t1"))).lower()
        row["design_path"] = str(item.get("design_path") or "")
        rows.append(row)
    return rows


def _validate_batch_manifest(
    path: Path,
    payload: Mapping[str, object],
    issues: List[str],
) -> None:
    if not path.is_file():
        issues.append(f"missing batch manifest: {path}")
        return
    try:
        with path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = tuple(reader.fieldnames or ())
            rows = list(reader)
    except (OSError, csv.Error) as error:
        issues.append(f"invalid batch manifest: {error}")
        return
    if fields != BATCH_MANIFEST_FIELDS:
        issues.append(
            "batch manifest columns do not match the generated plan: "
            + ", ".join(fields)
        )
        return
    if rows != batch_manifest_rows(payload):
        issues.append("batch manifest contents do not match batch.yaml")


def _validate_run_manifest(
    path: Path,
    *,
    session: str,
    configured_runs: Sequence[str],
    issues: List[str],
) -> None:
    if not path.is_file():
        issues.append(f"{session}: missing run manifest: {path}")
        return
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(manifest, Mapping):
            raise TypeError("root must be an object")
        series = manifest["series"]
        mappings = manifest["run_mapping"]
        if not isinstance(series, list) or any(
            not isinstance(item, Mapping) for item in series
        ):
            raise TypeError("series must be a list of objects")
        if not isinstance(mappings, list) or any(
            not isinstance(mapping, Mapping) for mapping in mappings
        ):
            raise TypeError("run_mapping must be a list of objects")
        if any(
            not isinstance(mapping.get("run"), str)
            for mapping in mappings
        ):
            raise TypeError("run_mapping run values must be strings")
        if any(
            not isinstance(mapping.get("series_number"), int)
            or isinstance(mapping.get("series_number"), bool)
            for mapping in mappings
        ):
            raise TypeError("run_mapping series_number values must be integers")
        if any(
            not isinstance(mapping.get("selected"), bool) for mapping in mappings
        ):
            raise TypeError("run_mapping selected values must be boolean")
    except (json.JSONDecodeError, KeyError, OSError, TypeError) as error:
        issues.append(f"{session}: invalid run manifest: {error}")
        return

    mapped_runs = [mapping.get("run") for mapping in mappings]
    expected_runs = [f"{index:02d}" for index in range(1, len(mappings) + 1)]
    if mapped_runs != expected_runs:
        issues.append(
            f"{session}: run manifest labels {mapped_runs} are not {expected_runs}"
        )
    selected = [
        mapping.get("run") for mapping in mappings if mapping.get("selected") is True
    ]
    if selected != list(configured_runs):
        issues.append(
            f"{session}: run manifest selects {selected}, "
            f"config selects {list(configured_runs)}"
        )
    mapped_series = [mapping.get("series_number") for mapping in mappings]
    bold_series = [item for item in series if item.get("kind") == "bold"]
    bold_numbers = [item.get("series_number") for item in bold_series]
    if len(set(mapped_runs)) != len(mapped_runs):
        issues.append(f"{session}: run manifest contains duplicate run labels")
    if len(set(mapped_series)) != len(mapped_series):
        issues.append(f"{session}: run manifest maps multiple runs to one series")
    if len(set(bold_numbers)) != len(bold_numbers):
        issues.append(f"{session}: run manifest contains duplicate BOLD series")
    if len(mappings) != len(bold_series) or set(mapped_series) != set(bold_numbers):
        issues.append(
            f"{session}: run manifest does not map every discovered BOLD series"
        )


def validate_batch_plan_artifacts(
    path: Path,
    payload: Mapping[str, object],
    *,
    require_external_sources: bool = False,
) -> Dict[str, object]:
    """Validate companion files before confirmation or execution."""
    batch_path = Path(path).expanduser().resolve()
    issues: List[str] = []
    batch_manifest = batch_path.with_name("batch_manifest.tsv")
    _validate_batch_manifest(batch_manifest, payload, issues)

    batch_subject = payload.get("subject")
    if not isinstance(batch_subject, str) or not batch_subject:
        issues.append("batch subject is missing")
    batch_workdir_value = payload.get("workdir")
    batch_workdir = None
    if not isinstance(batch_workdir_value, str) or not batch_workdir_value:
        issues.append("batch workdir is missing")
    else:
        batch_workdir = Path(batch_workdir_value).expanduser().resolve()
        if batch_workdir != batch_path.parent:
            issues.append(
                f"batch workdir {batch_workdir} does not contain {batch_path.name}"
            )

    checked_sessions = []
    for item in payload["sessions"]:
        session = str(item["session"])
        config_value = item.get("config")
        if not config_value:
            issues.append(f"{session}: batch entry has no config path")
            continue
        config_path = Path(str(config_value)).expanduser().resolve()
        if batch_workdir is not None:
            expected_config = batch_workdir / session / "pipeline.yaml"
            if config_path != expected_config:
                issues.append(
                    f"{session}: config path {config_path} is not {expected_config}"
                )
        if not config_path.is_file():
            issues.append(f"{session}: missing pipeline config: {config_path}")
            continue
        try:
            config = PipelineConfig.from_file(config_path)
        except (OSError, ValueError) as error:
            issues.append(f"{session}: invalid pipeline config: {error}")
            continue
        configured_subject = config.data["selection"]["subjects"][0]
        configured_session = config.data["selection"]["sessions"][0]
        configured_runs = config.data["selection"]["runs"]
        if configured_subject != batch_subject:
            issues.append(
                f"{session}: config selects {configured_subject} instead of "
                f"{batch_subject}"
            )
        if configured_session != session:
            issues.append(
                f"{session}: config selects {configured_session} instead of {session}"
            )
        planned_runs = item.get("runs")
        if not isinstance(planned_runs, list):
            issues.append(f"{session}: batch runs must be a list")
        elif configured_runs != [str(run) for run in planned_runs]:
            issues.append(
                f"{session}: config runs {configured_runs} do not match "
                f"batch runs {planned_runs}"
            )
        if batch_workdir is not None and config.workdir != batch_workdir:
            issues.append(
                f"{session}: config workdir {config.workdir} does not match "
                f"batch workdir {batch_workdir}"
            )
        source_dir = item.get("source_dir")
        if not isinstance(source_dir, str) or not source_dir:
            issues.append(f"{session}: batch source_dir is missing")
        else:
            configured_root = (
                Path(config.data["dataset"]["root"]).expanduser().resolve()
            )
            planned_root = Path(source_dir).expanduser().resolve()
            if configured_root != planned_root:
                issues.append(
                    f"{session}: config dataset root {configured_root} does not "
                    f"match batch source {planned_root}"
                )
            elif not configured_root.is_dir():
                issues.append(
                    f"{session}: DICOM source directory is missing: {configured_root}"
                )
        manifest_path = config.session_workdir / "run_manifest.json"
        _validate_run_manifest(
            manifest_path,
            session=session,
            configured_runs=configured_runs,
            issues=issues,
        )

        dcm_config = Path(
            config.data["conversion"]["dcm2bids_config"]
        ).expanduser().resolve()
        if not dcm_config.is_file():
            issues.append(f"{session}: missing dcm2bids config: {dcm_config}")
        else:
            try:
                dcm_payload = json.loads(dcm_config.read_text(encoding="utf-8"))
                if not isinstance(dcm_payload, dict):
                    raise TypeError("root must be an object")
            except (json.JSONDecodeError, OSError, TypeError) as error:
                issues.append(f"{session}: invalid dcm2bids config: {error}")

        sources = config.data["dataset"]["additional_sources"]
        if not isinstance(sources, list):
            issues.append(f"{session}: dataset.additional_sources must be a list")
            continue
        selected_external_sources = [
            source
            for source in sources
            if isinstance(source, Mapping)
            and source.get("kind") == "external_t1"
            and source.get("selected") is True
        ]
        t1_source = item.get("t1_source")
        if t1_source not in {"external", "dicom", "shared_ses-01"}:
            issues.append(f"{session}: invalid batch T1 source: {t1_source!r}")
        elif t1_source == "external" and len(selected_external_sources) != 1:
            issues.append(f"{session}: batch expects exactly one external T1 source")
        elif t1_source != "external" and selected_external_sources:
            issues.append(f"{session}: batch T1 source conflicts with external T1")
        selector = config.data["anatomical"]["t1_selector"]
        expected_strategy = (
            "shared_session_preprocessed"
            if t1_source == "shared_ses-01"
            else "same_session_first_valid"
        )
        if selector.get("strategy") != expected_strategy:
            issues.append(
                f"{session}: anatomical strategy {selector.get('strategy')} does "
                f"not match T1 source {t1_source}"
            )
        for source in sources:
            if not isinstance(source, Mapping):
                issues.append(f"{session}: invalid additional source record")
                continue
            if source.get("kind") != "external_t1" or source.get("selected") is not True:
                continue
            required = {
                "path",
                "sidecar_path",
                "staged_path",
                "staged_sidecar_path",
                "sha256",
                "source_sidecar_sha256",
                "staged_sidecar_sha256",
            }
            missing_fields = sorted(required.difference(source))
            if missing_fields:
                issues.append(
                    f"{session}: external T1 provenance is missing "
                    + ", ".join(missing_fields)
                )
                continue
            subject = config.data["selection"]["subjects"][0]
            expected_dir = (
                Path(config.data["outputs"]["bids_dir"]).expanduser().resolve()
                / subject
                / session
                / "anat"
            )
            staged = Path(str(source["staged_path"])).expanduser().resolve()
            staged_sidecar = (
                Path(str(source["staged_sidecar_path"])).expanduser().resolve()
            )
            expected_t1 = expected_dir / f"{subject}_{session}_T1w.nii.gz"
            expected_sidecar = expected_dir / f"{subject}_{session}_T1w.json"
            if staged != expected_t1 or staged_sidecar != expected_sidecar:
                issues.append(f"{session}: external T1 is not at canonical BIDS paths")
            artifacts = [
                ("staged external T1", staged, str(source["sha256"])),
                (
                    "staged external T1 sidecar",
                    staged_sidecar,
                    str(source["staged_sidecar_sha256"]),
                ),
            ]
            if require_external_sources:
                artifacts.extend(
                    [
                        (
                            "external T1 source",
                            Path(str(source["path"])).expanduser().resolve(),
                            str(source["sha256"]),
                        ),
                        (
                            "external T1 source sidecar",
                            Path(str(source["sidecar_path"])).expanduser().resolve(),
                            str(source["source_sidecar_sha256"]),
                        ),
                    ]
                )
            for label, artifact, expected_hash in artifacts:
                if artifact.is_symlink():
                    issues.append(
                        f"{session}: {label} must not be a symlink: {artifact}"
                    )
                elif not artifact.is_file():
                    issues.append(f"{session}: missing {label}: {artifact}")
                elif file_sha256(artifact) != expected_hash:
                    issues.append(f"{session}: hash mismatch for {label}: {artifact}")
        checked_sessions.append(session)

    if issues:
        raise ValueError("batch plan preflight failed:\n- " + "\n- ".join(issues))
    return {
        "valid": True,
        "batch": str(batch_path),
        "checked_sessions": checked_sessions,
    }
