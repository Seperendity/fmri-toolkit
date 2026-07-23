import json
from pathlib import Path

import pytest

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.reference_validation import validate_preprocessing_reference

from test_config import minimal_config


def _config(tmp_path: Path) -> PipelineConfig:
    data = minimal_config(tmp_path)
    design = tmp_path / "design.npy"
    design.write_bytes(b"design")
    data["glm"]["design"]["path"] = str(design)
    return PipelineConfig.from_dict(data)


def test_reference_validation_accepts_identical_artifacts(tmp_path):
    config = _config(tmp_path)
    generated = (
        Path(config.data["outputs"]["preproc_dir"]) / "sub-01" / "ses-01" / "run-01"
    )
    reference = tmp_path / "reference" / "sub-01" / "ses-01" / "run-01"
    generated.mkdir(parents=True)
    reference.mkdir(parents=True)
    (generated / "result.bin").write_bytes(b"same")
    (reference / "result.bin").write_bytes(b"same")

    report = validate_preprocessing_reference(
        config, tmp_path / "reference", artifact_names=["result.bin"],
    )

    assert report["valid"] is True
    saved = json.loads(Path(report["report_path"]).read_text(encoding="utf-8"))
    assert saved["runs"][0]["compared_artifacts"] == 1


def test_reference_validation_reports_mismatch(tmp_path):
    config = _config(tmp_path)
    generated = (
        Path(config.data["outputs"]["preproc_dir"]) / "sub-01" / "ses-01" / "run-01"
    )
    reference = tmp_path / "reference" / "sub-01" / "ses-01" / "run-01"
    generated.mkdir(parents=True)
    reference.mkdir(parents=True)
    (generated / "result.bin").write_bytes(b"new")
    (reference / "result.bin").write_bytes(b"old")

    with pytest.raises(ValueError, match="run-01"):
        validate_preprocessing_reference(
            config, tmp_path / "reference", artifact_names=["result.bin"],
        )

    saved = json.loads(
        (
            Path(config.data["outputs"]["qc_dir"]) / "preproc_reference_validation.json"
        ).read_text(encoding="utf-8")
    )
    assert saved["valid"] is False
    assert saved["runs"][0]["mismatches"] == ["result.bin"]
