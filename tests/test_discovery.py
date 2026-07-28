import json

import numpy as np
from pathlib import Path

from fmri_pipeline.discovery import (
    DicomSeries,
    build_sample_plan,
    classify_series,
    load_series,
    _inspect_design,
    write_dcm2bids_config,
)


def test_series_classification():
    assert (
        classify_series({"SeriesDescription": "t1_mprage", "MRAcquisitionType": "3D"})
        == "t1w"
    )
    assert (
        classify_series({"SeriesDescription": "TASK1_bold_AP", "Modality": "MR"})
        == "bold"
    )
    assert (
        classify_series({"SeriesDescription": "gre_field_mapping", "ImageType": ["P"]})
        == "phasediff"
    )
    assert (
        classify_series({"SeriesDescription": "gre_field_mapping", "EchoNumber": 1})
        == "magnitude1"
    )


def test_load_series_links_source_and_counts_files(tmp_path: Path):
    source = tmp_path / "source"
    task = source / "TASK1_BOLD_AP_0006"
    task.mkdir(parents=True)
    for index in range(3):
        (task / f"{index}.IMA").write_bytes(b"dicom")
    probe = tmp_path / "probe"
    probe.mkdir()
    metadata = {
        "SeriesNumber": 6,
        "SeriesDescription": "TASK1_bold_AP",
        "ProtocolName": "TASK1_bold_AP",
        "Modality": "MR",
        "RepetitionTime": 1.5,
        "EffectiveEchoSpacing": 0.000275003,
        "PhaseEncodingDirection": "j-",
        "SliceTiming": [0.0, 0.5],
    }
    (probe / "series_6_TASK1.json").write_text(json.dumps(metadata), encoding="utf-8")
    result = load_series(probe, source)
    assert len(result) == 1
    assert result[0].kind == "bold"
    assert result[0].file_count == 3
    assert result[0].source_dir == str(task.resolve())


def test_dcm2bids_config_uses_v3_entity_keys(tmp_path: Path):
    path = write_dcm2bids_config(tmp_path / "config.json")
    payload = json.loads(path.read_text(encoding="utf-8"))
    functional = next(
        item for item in payload["descriptions"] if item["datatype"] == "func"
    )
    assert functional["custom_entities"] == "task-visual"
    assert functional["sidecar_changes"] == {"TaskName": "visual"}


def test_series_number_disambiguates_same_description_directories(tmp_path: Path):
    source = tmp_path / "source"
    expected = source / "TASK1_bold_AP_0006"
    expected.mkdir(parents=True)
    (source / "TASK1_bold_AP_0007").mkdir()
    probe = tmp_path / "probe"
    probe.mkdir()
    metadata = {
        "SeriesNumber": 6,
        "SeriesDescription": "TASK1_bold_AP",
        "ProtocolName": "TASK1_bold_AP",
        "Modality": "MR",
    }
    (probe / "series_6_TASK1.json").write_text(json.dumps(metadata), encoding="utf-8")
    assert load_series(probe, source)[0].source_dir == str(expected.resolve())


def test_ambiguous_description_only_source_match_is_not_guessed(tmp_path: Path):
    source = tmp_path / "source"
    (source / "TASK1_bold_AP_first").mkdir(parents=True)
    (source / "TASK1_bold_AP_second").mkdir()
    probe = tmp_path / "probe"
    probe.mkdir()
    metadata = {
        "SeriesNumber": 6,
        "SeriesDescription": "TASK1_bold_AP",
        "ProtocolName": "TASK1_bold_AP",
        "Modality": "MR",
    }
    (probe / "series_6_TASK1.json").write_text(json.dumps(metadata), encoding="utf-8")
    assert load_series(probe, source)[0].source_dir is None


def test_design_inspection_validates_study_contract(tmp_path: Path):
    path = tmp_path / "design.npy"
    design = np.zeros((1, 1, 332, 105), dtype=np.float32)
    for index in range(105):
        design[0, 0, index, index] = 1
    np.save(path, design)
    info = _inspect_design(path, detected_runs=1, dicom_volumes=334)
    assert info["status"] == "auto_verified"
    assert info["events_per_run"] == [105]
    assert info["inferred_stimuli_per_run"] == 105
    assert info["inferred_drop_last_trs"] == 2

    design = np.zeros((1, 1, 332, 63), dtype=np.float32)
    for index in range(63):
        design[0, 0, index, index] = 1
    np.save(path, design)
    info = _inspect_design(path, detected_runs=1, dicom_volumes=334)
    assert info["status"] == "auto_verified"
    assert info["events_per_run"] == [63]
    assert info["inferred_stimuli_per_run"] == 63

    design[0, 0, 0, 1] = 1
    np.save(path, design)
    info = _inspect_design(path, detected_runs=1, dicom_volumes=334)
    assert info["status"] == "conflict"
    assert "design has overlapping conditions within a TR" in info["issues"]


def test_sample_plan_uses_explicit_dataset_identity_and_freesurfer_mapping(
    tmp_path: Path,
    monkeypatch,
):
    monkeypatch.setenv("FSLDIR", str(tmp_path / "tools" / "fsl"))
    monkeypatch.setenv("FREESURFER_HOME", str(tmp_path / "tools" / "freesurfer"))
    monkeypatch.setenv("SUBJECTS_DIR", str(tmp_path / "subjects"))
    bold = DicomSeries(
        series_number=6,
        description="TASK1_bold_AP",
        protocol="TASK1_bold_AP",
        modality="MR",
        kind="bold",
        json_path=str(tmp_path / "bold.json"),
        source_dir=None,
        file_count=334,
        repetition_time=1.5,
        echo_time=0.03,
        effective_echo_spacing=0.000275003,
        phase_encoding_direction="j-",
        slice_timing_count=60,
    )
    config = build_sample_plan(
        source_root=tmp_path,
        workdir=tmp_path / "work",
        subject="04",
        session="01",
        design_path=tmp_path / "design.npy",
        series=[bold],
        selected_runs=["1"],
        dataset_id="study",
        authors=["Researcher"],
        freesurfer_subject="sub04_recon",
        slice_timing_file=tmp_path / "tcustom_epi.txt",
    )
    assert config.data["dataset"]["id"] == "study"
    assert config.data["dataset"]["authors"] == ["Researcher"]
    assert config.data["selection"]["subjects"] == ["sub-04"]
    assert config.data["selection"]["sessions"] == ["ses-01"]
    assert config.data["selection"]["runs"] == ["01"]
    assert config.data["freesurfer"]["subject_mapping"] == {"sub-04": "sub04_recon"}
    assert config.data["conversion"]["command"] == "dcm2bids"
    assert config.data["execution"]["fsl_dir"] == str(tmp_path / "tools" / "fsl")
    assert config.data["execution"]["freesurfer_home"] == str(
        tmp_path / "tools" / "freesurfer"
    )
    assert config.data["freesurfer"]["subjects_dir"] == str(tmp_path / "subjects")
    expected_mask = (
        tmp_path
        / "subjects"
        / "fsaverage5"
        / "label"
        / "{hemi}.nsdgeneral.mgz"
    )
    assert config.data["surface"]["mask"] == str(expected_mask)
    assert config.data["preprocessing"]["slice_timing"] == {
        "mode": "fixed_file",
        "path": str((tmp_path / "tcustom_epi.txt").resolve()),
    }
    timing_review = config.data["review"]["parameters"][
        "/preprocessing/slice_timing"
    ]
    assert timing_review == {
        "source": "fixed_file",
        "status": "needs_confirmation",
        "value": str((tmp_path / "tcustom_epi.txt").resolve()),
    }
    assert (
        "/selection/subjects",
        "needs_confirmation",
    ) in config.unresolved_parameters()
    assert ("/selection/runs", "needs_confirmation") in config.unresolved_parameters()
