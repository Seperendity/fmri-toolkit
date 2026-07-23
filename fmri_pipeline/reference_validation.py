"""Byte-for-byte validation against historical preprocessing outputs."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Dict, Iterable, List, Union

from .config import PipelineConfig


REFERENCE_PREPROCESSING_ARTIFACTS = (
    "f_skip_stc_mc.nii.gz.par",
    "f_skip_stc_mc.nii.gz_mean_reg.nii.gz",
    "f_skip_stc_mc_fm.mat",
    "f_skip_stc_mc_fm_init.mat",
    "f_skip_stc_mc_fm_inv.mat",
    "f_skip_stc_mc_fm_fieldmap2str.mat",
    "f_skip_stc_mc_fm_fieldmap2str_init.mat",
    "f_skip_stc_mc_fm_fieldmaprads2epi.mat",
    "f_skip_stc_mc_fm_fieldmap2str.nii.gz",
    "f_skip_stc_mc_fm_fieldmaprads2str.nii.gz",
    "f_skip_stc_mc_fm_fieldmaprads2str_pad0.nii.gz",
    "f_skip_stc_mc_fm_fieldmaprads2str_dilated.nii.gz",
    "f_skip_stc_mc_fm_fieldmaprads2epi.nii.gz",
    "f_skip_stc_mc_fm_fieldmaprads2epi_shift.nii.gz",
    "f_skip_stc_mc_fm_fast_wmedge.nii.gz",
    "f_skip_stc_mc_fm_fast_wmseg.nii.gz",
    "f_skip_stc_mc_fm_warp.nii.gz",
    "f_skip_stc_mc_fm_1vol.nii.gz",
    "f_skip_stc_mc_fm.nii.gz",
    "f_downsampled.nii.gz",
)


def _sha256(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json(path: Path, payload: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, ensure_ascii=False)


def validate_preprocessing_reference(
    config: PipelineConfig,
    reference_preproc_root: Union[Path, str],
    *,
    output_path: Union[Path, str, None] = None,
    artifact_names: Iterable[str] = REFERENCE_PREPROCESSING_ARTIFACTS,
) -> Dict[str, object]:
    """Compare selected runs with a read-only historical preprocessing tree."""

    subject = config.data["selection"]["subjects"][0]
    session = config.data["selection"]["sessions"][0]
    runs = config.data["selection"]["runs"]
    generated_session = Path(config.data["outputs"]["preproc_dir"]) / subject / session
    reference_session = Path(reference_preproc_root) / subject / session
    required = tuple(artifact_names)
    run_reports: List[Dict[str, object]] = []

    for run in runs:
        generated_run = generated_session / f"run-{run}"
        reference_run = reference_session / f"run-{run}"
        missing_generated = [
            name for name in required if not (generated_run / name).is_file()
        ]
        missing_reference = [
            name for name in required if not (reference_run / name).is_file()
        ]
        comparisons = []
        for name in required:
            generated = generated_run / name
            reference = reference_run / name
            if not generated.is_file() or not reference.is_file():
                continue
            generated_hash = _sha256(generated)
            reference_hash = _sha256(reference)
            comparisons.append(
                {
                    "artifact": name,
                    "generated_sha256": generated_hash,
                    "reference_sha256": reference_hash,
                    "matches": generated_hash == reference_hash,
                }
            )
        mismatches = [
            row["artifact"] for row in comparisons if not bool(row["matches"])
        ]
        run_reports.append(
            {
                "run": run,
                "generated_dir": str(generated_run),
                "reference_dir": str(reference_run),
                "expected_artifacts": len(required),
                "compared_artifacts": len(comparisons),
                "missing_generated": missing_generated,
                "missing_reference": missing_reference,
                "mismatches": mismatches,
                "valid": not missing_generated
                and not missing_reference
                and not mismatches
                and len(comparisons) == len(required),
                "artifacts": comparisons,
            }
        )

    report: Dict[str, object] = {
        "subject": subject,
        "session": session,
        "runs": run_reports,
        "valid": bool(run_reports) and all(bool(row["valid"]) for row in run_reports),
    }
    destination = (
        Path(output_path)
        if output_path is not None
        else Path(config.data["outputs"]["qc_dir"])
        / "preproc_reference_validation.json"
    )
    _write_json(destination, report)
    report["report_path"] = str(destination)
    if not report["valid"]:
        failed = ", ".join(
            f"run-{row['run']}" for row in run_reports if not bool(row["valid"])
        )
        raise ValueError(
            f"preprocessing reference validation failed for {failed}; "
            f"see {destination}"
        )
    return report
