import json
from pathlib import Path

import numpy as np

from fmri_pipeline.bids_finalize import finalize_bids_dataset, write_events_files
from fmri_pipeline.config import PipelineConfig
from test_config import minimal_config


def test_finalize_adds_required_metadata_and_events(tmp_path: Path):
    data = minimal_config(tmp_path)
    work = Path(data["outputs"]["workdir"])
    bids = Path(data["outputs"]["bids_dir"])
    data["dataset"]["id"] = "fixture"
    data["dataset"]["authors"] = ["Researcher"]
    data["glm"]["design"] = {
        "path": str(work / "design.npy"),
        "selected_run_indices": [0],
    }
    design = np.zeros((1, 1, 5, 3), dtype=np.float32)
    design[0, 0, 2, 1] = 1
    work.mkdir(parents=True)
    np.save(work / "design.npy", design)

    func = bids / "sub-01" / "ses-01" / "func"
    fmap = bids / "sub-01" / "ses-01" / "fmap"
    func.mkdir(parents=True)
    scratch = bids / "tmp_dcm2bids"
    scratch.mkdir(parents=True)
    (scratch / "source-metadata-name_probe.json").write_text(
        json.dumps({"StudyDescription": "Sensitive value"}), encoding="utf-8"
    )
    fmap.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    bold.write_bytes(b"fixture")
    (func / "sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps(
            {
                "RepetitionTime": 1.5,
                "ProcedureStepDescription": "Sensitive value",
                "InstitutionName": "Sensitive value",
                "DeviceSerialNumber": "Sensitive value",
                "AcquisitionTime": "120000.000000",
            }
        ),
        encoding="utf-8",
    )
    for suffix, echo in (
        ("magnitude1", 0.00492),
        ("magnitude2", 0.00738),
        ("phasediff", 0.00738),
    ):
        (fmap / f"sub-01_ses-01_{suffix}.nii.gz").write_bytes(b"fixture")
        (fmap / f"sub-01_ses-01_{suffix}.json").write_text(
            json.dumps({"EchoTime": echo}), encoding="utf-8"
        )

    result = finalize_bids_dataset(PipelineConfig.from_dict(data))
    assert result["bold_sidecars_updated"] == 1
    assert str(bids / "dataset_description.json") in result["json_artifacts"]
    assert (
        str(func / "sub-01_ses-01_task-visual_run-01_bold.json")
        in result["json_artifacts"]
    )
    assert result["readme"] == str(bids / "README")
    assert result["bidsignore"] == str(bids / ".bidsignore")
    description = json.loads((bids / "dataset_description.json").read_text())
    assert description["BIDSVersion"] == "1.9.0"
    assert description["GeneratedBy"][0]["Name"] == "fmri-toolkit"
    assert description["Authors"] == ["Researcher"]
    bold_json = json.loads(
        (func / "sub-01_ses-01_task-visual_run-01_bold.json").read_text()
    )
    assert bold_json["TaskName"] == "visual"
    assert "ProcedureStepDescription" not in bold_json
    assert "InstitutionName" not in bold_json
    assert "DeviceSerialNumber" not in bold_json
    assert "AcquisitionTime" not in bold_json
    assert result["sidecar_fields_removed"] == {
        "AcquisitionTime": 1,
        "DeviceSerialNumber": 1,
        "InstitutionName": 1,
        "ProcedureStepDescription": 1,
    }
    assert result["temporary_tree_removed"] is True
    assert result["temporary_tree_absent"] is True
    assert not scratch.exists()
    phase_json = json.loads((fmap / "sub-01_ses-01_phasediff.json").read_text())
    assert phase_json["EchoTime1"] == 0.00492
    assert phase_json["EchoTime2"] == 0.00738
    events = func / "sub-01_ses-01_task-visual_run-01_events.tsv"
    event_rows = events.read_text().splitlines()
    assert event_rows[0] == "onset\tduration\ttrial_type"
    assert event_rows[1] == "3.000000\t3.000000\tcondition-0002"
    event_mtime = events.stat().st_mtime_ns
    write_events_files(PipelineConfig.from_dict(data))
    assert events.stat().st_mtime_ns == event_mtime


def test_events_follow_bids_run_entity_not_query_position(tmp_path: Path):
    data = minimal_config(tmp_path)
    work = Path(data["outputs"]["workdir"])
    bids = Path(data["outputs"]["bids_dir"])
    data["selection"]["runs"] = ["02"]
    data["glm"]["design"] = {
        "path": str(work / "design.npy"),
        "selected_run_indices": [1],
    }
    design = np.zeros((1, 2, 5, 3), dtype=np.float32)
    design[0, 0, 1, 0] = 1
    design[0, 1, 3, 2] = 1
    work.mkdir(parents=True)
    np.save(work / "design.npy", design)

    func = bids / "sub-01" / "ses-01" / "func"
    fmap = bids / "sub-01" / "ses-01" / "fmap"
    func.mkdir(parents=True)
    fmap.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-02_bold.nii.gz"
    bold.write_bytes(b"fixture")
    (func / "sub-01_ses-01_task-visual_run-02_bold.json").write_text(
        json.dumps({"RepetitionTime": 2.0}), encoding="utf-8"
    )
    for suffix, echo in (
        ("magnitude1", 0.00492),
        ("magnitude2", 0.00738),
        ("phasediff", 0.00738),
    ):
        (fmap / f"sub-01_ses-01_{suffix}.nii.gz").write_bytes(b"fixture")
        (fmap / f"sub-01_ses-01_{suffix}.json").write_text(
            json.dumps({"EchoTime": echo}), encoding="utf-8"
        )

    finalize_bids_dataset(PipelineConfig.from_dict(data))
    events = func / "sub-01_ses-01_task-visual_run-02_events.tsv"
    assert events.read_text().splitlines()[1] == ("6.000000\t3.000000\tcondition-0003")


def test_events_reject_non_binary_or_overlapping_design(tmp_path: Path):
    data = minimal_config(tmp_path)
    work = Path(data["outputs"]["workdir"])
    bids = Path(data["outputs"]["bids_dir"])
    data["glm"]["design"] = {
        "path": str(work / "design.npy"),
        "selected_run_indices": [0],
    }
    design = np.zeros((1, 1, 5, 3), dtype=np.float32)
    design[0, 0, 2, :2] = 1
    work.mkdir(parents=True)
    np.save(work / "design.npy", design)
    func = bids / "sub-01" / "ses-01" / "func"
    fmap = bids / "sub-01" / "ses-01" / "fmap"
    func.mkdir(parents=True)
    fmap.mkdir(parents=True)
    (func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz").write_bytes(b"fixture")
    (func / "sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
    )
    for suffix, echo in (
        ("magnitude1", 0.00492),
        ("magnitude2", 0.00738),
        ("phasediff", 0.00738),
    ):
        (fmap / f"sub-01_ses-01_{suffix}.nii.gz").write_bytes(b"fixture")
        (fmap / f"sub-01_ses-01_{suffix}.json").write_text(
            json.dumps({"EchoTime": echo}), encoding="utf-8"
        )

    import pytest

    with pytest.raises(ValueError, match="multiple active conditions"):
        finalize_bids_dataset(PipelineConfig.from_dict(data))


def test_finalize_allows_pending_design_without_events(tmp_path: Path):
    data = minimal_config(tmp_path)
    bids = Path(data["outputs"]["bids_dir"])
    data["glm"]["design"] = {
        "provider": "pending",
        "path": None,
        "selected_run_indices": [0],
    }
    data["glm"]["drop_last_trs"] = None
    func = bids / "sub-01" / "ses-01" / "func"
    fmap = bids / "sub-01" / "ses-01" / "fmap"
    func.mkdir(parents=True)
    fmap.mkdir(parents=True)
    bold = func / "sub-01_ses-01_task-visual_run-01_bold.nii.gz"
    bold.write_bytes(b"fixture")
    bold.with_name("sub-01_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
    )
    for suffix, echo in (
        ("magnitude1", 0.00492),
        ("magnitude2", 0.00738),
        ("phasediff", 0.00738),
    ):
        (fmap / f"sub-01_ses-01_{suffix}.nii.gz").write_bytes(b"fixture")
        (fmap / f"sub-01_ses-01_{suffix}.json").write_text(
            json.dumps({"EchoTime": echo}), encoding="utf-8"
        )

    result = finalize_bids_dataset(PipelineConfig.from_dict(data))
    assert result["events_written"] == []
    assert not (func / "sub-01_ses-01_task-visual_run-01_events.tsv").exists()
    assert "when available" in (bids / "README").read_text()
