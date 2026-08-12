import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest
import yaml

from fmri_pipeline.batch import (
    SessionCandidate,
    attach_designs,
    build_batch_plan,
    confirm_batch,
    discover_session_directories,
    load_batch,
    run_batch,
    session_candidate,
)
from fmri_pipeline.batch_preflight import validate_batch_plan_artifacts
from fmri_pipeline.bids_finalize import _sanitize_bids_json
from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.discovery import DicomSeries


def _series(tmp_path: Path, *, t1: bool) -> list:
    source = str(tmp_path.resolve())

    def item(number, kind, echo=None):
        return DicomSeries(
            series_number=number,
            description="TASK1" if kind == "bold" else kind,
            protocol="TASK1" if kind == "bold" else kind,
            modality="MR",
            kind=kind,
            json_path=str(tmp_path / f"{kind}.json"),
            source_dir=source,
            file_count=334 if kind == "bold" else 1,
            repetition_time=1.5 if kind == "bold" else None,
            echo_time=echo,
            effective_echo_spacing=0.000275003 if kind == "bold" else None,
            phase_encoding_direction="j-" if kind == "bold" else None,
            slice_timing_count=60 if kind == "bold" else 0,
        )

    result = [
        item(6, "bold"),
        item(3, "magnitude1", 0.00492),
        item(4, "magnitude2", 0.00738),
        item(5, "phasediff", 0.00738),
    ]
    if t1:
        result.append(item(2, "t1w"))
    return result


def _candidate(path: Path, timestamp: str, *, t1: bool) -> SessionCandidate:
    path.mkdir(parents=True)
    return SessionCandidate(path, _series(path, t1=t1), timestamp, "test")


def _build_batch(tmp_path, candidates, name="batch", **overrides):
    parameters = {
        "data_root": tmp_path / "raw",
        "workdir": tmp_path / "workdirs" / name,
        "subject": "sub-05",
        "candidates": candidates,
        "design_root": None,
        "selected_runs": None,
        "dataset_id": "visual-study",
        "authors": ["Researcher"],
        "freesurfer_subject": "sub05",
    }
    parameters.update(overrides)
    return build_batch_plan(**parameters)


def test_discover_session_directories_ignores_canonical_design_dir(tmp_path):
    source = tmp_path / "subject"
    first = source / "scan_20250607_120000"
    second = source / "scan_20250608_120000"
    first.mkdir(parents=True)
    second.mkdir()
    (source / "Session_design").mkdir()

    assert discover_session_directories(source) == [
        first.resolve(),
        second.resolve(),
    ]


def test_session_time_prefers_dicom_metadata_and_falls_back_to_directory(tmp_path):
    source = tmp_path / "scan_20250606_145246_163000"
    source.mkdir()
    sidecar = tmp_path / "series.json"
    sidecar.write_text(
        json.dumps({"AcquisitionDateTime": "20250607120102.123456"}), encoding="utf-8",
    )
    series = _series(source, t1=True)
    series[0] = DicomSeries(**{**series[0].__dict__, "json_path": str(sidecar)})
    candidate = session_candidate(source, series)
    assert candidate.acquisition_time == "20250607120102123456"
    assert candidate.time_source == "dicom_metadata"

    fallback = session_candidate(source, _series(source, t1=True))
    assert fallback.acquisition_time == "20250606145246000000"
    assert fallback.time_source == "directory_timestamp"


def test_batch_plan_orders_sessions_reuses_t1_and_allows_pending_design(tmp_path):
    data_root = tmp_path / "raw"
    later = _candidate(
        data_root / "scan_20250608_120000", "20250608120000000000", t1=False
    )
    earlier = _candidate(
        data_root / "scan_20250607_120000", "20250607120000000000", t1=True
    )
    batch_path = build_batch_plan(
        data_root=data_root,
        workdir=tmp_path / "workdirs" / "sub-05",
        subject="sub-05",
        candidates=[later, earlier],
        design_root=None,
        selected_runs=None,
        dataset_id="visual-study",
        authors=["Researcher"],
        freesurfer_subject="sub05",
    )
    batch = yaml.safe_load(batch_path.read_text())
    assert [item["session"] for item in batch["sessions"]] == ["ses-01", "ses-02"]
    assert batch["anatomy_session"] == "ses-01"
    assert batch["batch_execution"]["mri_convert_memory_gb"] == 24.0
    assert batch_path.with_name("batch_manifest.tsv").is_file()

    first = PipelineConfig.from_file(batch["sessions"][0]["config"])
    second = PipelineConfig.from_file(batch["sessions"][1]["config"])
    shared_preproc = str((tmp_path / "workdirs" / "sub-05" / "preproc").resolve())
    shared_workdir = str((tmp_path / "workdirs" / "sub-05").resolve())
    assert first.data["outputs"]["workdir"] == shared_workdir
    assert second.data["outputs"]["workdir"] == shared_workdir
    assert first.data["outputs"]["preproc_dir"] == shared_preproc
    assert second.data["outputs"]["preproc_dir"] == shared_preproc
    assert first.data["beta_extraction"]["remove_every_n"] is None
    assert second.data["beta_extraction"]["remove_every_n"] is None
    assert first.design_pending and second.design_pending
    assert first.data["anatomical"]["t1_selector"] == {
        "strategy": "same_session_first_valid"
    }
    selector = second.data["anatomical"]["t1_selector"]
    assert selector["strategy"] == "shared_session_preprocessed"
    assert selector["source_session"] == "ses-01"
    assert selector["t1_path"].endswith("sub-05_ses-01_T1w.nii.gz")
    assert selector["preproc_dir"] == str(
        (
            tmp_path
            / "workdirs"
            / "sub-05"
            / "preproc"
            / "sub-05"
            / "ses-01"
            / "anat_fieldmap"
        ).resolve()
    )

    result = confirm_batch(batch_path, "Reviewer")
    assert result["confirmed_parameters"] > 0
    PipelineConfig.from_file(batch["sessions"][1]["config"]).assert_runnable(
        "preprocess_func"
    )


def test_batch_plan_requires_one_t1_in_ses01_and_none_later(tmp_path):
    data_root = tmp_path / "raw"

    missing = _candidate(
        data_root / "missing_20250607_120000",
        "20250607120000000000",
        t1=False,
    )
    with pytest.raises(ValueError, match="exactly one T1w series in ses-01"):
        _build_batch(tmp_path, [missing], "missing-t1")

    first = _candidate(
        data_root / "valid_20250607_120000",
        "20250607120000000000",
        t1=True,
    )
    duplicate_t1 = SessionCandidate(
        source_dir=first.source_dir,
        series=[*first.series, first.series[-1]],
        acquisition_time=first.acquisition_time,
        time_source=first.time_source,
    )
    with pytest.raises(ValueError, match="exactly one T1w series in ses-01"):
        _build_batch(tmp_path, [duplicate_t1], "duplicate-t1")

    later = _candidate(
        data_root / "extra_t1_20250608_120000",
        "20250608120000000000",
        t1=True,
    )
    with pytest.raises(ValueError, match="allows T1w only in ses-01"):
        _build_batch(tmp_path, [first, later], "later-t1")


def test_batch_plan_stages_external_t1_and_rejects_dicom_conflict(tmp_path):
    data_root = tmp_path / "raw"
    missing = _candidate(
        data_root / "missing_20250607_120000",
        "20250607120000000000",
        t1=False,
    )
    external = tmp_path / "existing" / "sub-05_ses-01_T1w.nii.gz"
    external.parent.mkdir()
    nib.save(
        nib.Nifti1Image(np.ones((3, 4, 5), dtype=np.float32), np.eye(4)),
        external,
    )
    external.with_name("sub-05_ses-01_T1w.json").write_text(
        json.dumps({"Manufacturer": "Test", "PatientName": "P005"}),
        encoding="utf-8",
    )

    batch_path = _build_batch(
        tmp_path,
        [missing],
        "external-t1",
        external_t1=external,
    )
    batch = yaml.safe_load(batch_path.read_text())
    assert batch["sessions"][0]["has_t1"] is True
    assert batch["sessions"][0]["t1_source"] == "external"
    config = PipelineConfig.from_file(batch["sessions"][0]["config"])
    provenance = config.data["dataset"]["additional_sources"][0]
    staged = Path(provenance["staged_path"])
    assert staged.is_file()
    assert staged.read_bytes() == external.read_bytes()
    staged_sidecar = Path(provenance["staged_sidecar_path"])
    assert "PatientName" not in json.loads(staged_sidecar.read_text())
    assert provenance["source_sidecar_sha256"] != provenance[
        "staged_sidecar_sha256"
    ]

    result = confirm_batch(batch_path, "Reviewer")
    assert result["confirmed_parameters"] > 0
    confirmed = PipelineConfig.from_file(batch["sessions"][0]["config"])
    assert confirmed.data["review"]["parameters"]["/anatomical/external_t1"][
        "status"
    ] == "confirmed"
    assert _sanitize_bids_json(Path(config.data["outputs"]["bids_dir"])) == {}
    validate_batch_plan_artifacts(batch_path, load_batch(batch_path))

    staged.write_bytes(b"tampered")
    with pytest.raises(ValueError, match="hash mismatch for staged external T1"):
        confirm_batch(batch_path, "Reviewer")

    discovered = _candidate(
        data_root / "dicom_20250608_120000",
        "20250608120000000000",
        t1=True,
    )
    with pytest.raises(ValueError, match="conflicts with a T1w series"):
        _build_batch(
            tmp_path,
            [discovered],
            "external-conflict",
            external_t1=external,
        )


def test_confirm_batch_preflight_reports_all_missing_artifacts(tmp_path):
    data_root = tmp_path / "raw"
    candidate = _candidate(
        data_root / "scan_20250607_120000",
        "20250607120000000000",
        t1=True,
    )
    batch_path = _build_batch(tmp_path, [candidate], "preflight-missing")
    payload = yaml.safe_load(batch_path.read_text())
    config = PipelineConfig.from_file(payload["sessions"][0]["config"])
    batch_path.with_name("batch_manifest.tsv").unlink()
    (config.session_workdir / "run_manifest.json").unlink()
    Path(config.data["conversion"]["dcm2bids_config"]).unlink()

    with pytest.raises(ValueError, match="batch plan preflight failed") as error:
        confirm_batch(batch_path, "Reviewer")
    message = str(error.value)
    assert "missing batch manifest" in message
    assert "missing run manifest" in message
    assert "missing dcm2bids config" in message


def test_batch_preflight_rejects_subject_drift_and_stale_review_manifest(tmp_path):
    data_root = tmp_path / "raw"
    candidate = _candidate(
        data_root / "scan_20250607_120000",
        "20250607120000000000",
        t1=True,
    )
    batch_path = _build_batch(tmp_path, [candidate], "preflight-drift")
    payload = load_batch(batch_path)
    config_path = Path(payload["sessions"][0]["config"])
    original_config = config_path.read_text(encoding="utf-8")
    config_data = yaml.safe_load(original_config)
    config_data["selection"]["subjects"] = ["sub-99"]
    config_path.write_text(
        yaml.safe_dump(config_data, sort_keys=False),
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="config selects sub-99 instead of sub-05"):
        confirm_batch(batch_path, "Reviewer")

    config_path.write_text(original_config, encoding="utf-8")
    manifest_path = batch_path.with_name("batch_manifest.tsv")
    manifest_path.write_text(
        manifest_path.read_text(encoding="utf-8") + "stale\n",
        encoding="utf-8",
    )
    with pytest.raises(
        ValueError,
        match="batch manifest contents do not match batch.yaml",
    ):
        confirm_batch(batch_path, "Reviewer")


def test_batch_plan_requires_ses01_override_and_registration_run(tmp_path):
    data_root = tmp_path / "raw"
    first = _candidate(
        data_root / "valid_20250607_120000",
        "20250607120000000000",
        t1=True,
    )
    second = _candidate(
        data_root / "valid_20250608_120000",
        "20250608120000000000",
        t1=False,
    )

    with pytest.raises(ValueError, match="requires anatomy_session ses-01"):
        _build_batch(
            tmp_path,
            [first, second],
            "wrong-anatomy",
            anatomy_session="ses-02",
        )

    first_bold = first.series[0]
    second_bold = DicomSeries(
        **{
            **first_bold.__dict__,
            "series_number": first_bold.series_number + 1,
            "json_path": str(first.source_dir / "bold2.json"),
        }
    )
    two_run_first = SessionCandidate(
        source_dir=first.source_dir,
        series=[*first.series, second_bold],
        acquisition_time=first.acquisition_time,
        time_source=first.time_source,
    )
    with pytest.raises(ValueError, match="run-01 must be selected"):
        _build_batch(
            tmp_path,
            [two_run_first, second],
            "missing-registration-run",
            selected_runs=["02"],
        )


def test_load_batch_rejects_protocol_field_tampering(tmp_path):
    batch = {
        "schema_version": 1,
        "anatomy_session": "ses-01",
        "sessions": [
            {
                "session": "ses-01",
                "acquisition_time": "20250607120000000000",
                "has_t1": True,
                "anatomy_source_session": "ses-01",
                "runs": ["01"],
            },
            {
                "session": "ses-02",
                "acquisition_time": "20250608120000000000",
                "has_t1": False,
                "anatomy_source_session": "ses-01",
                "runs": ["01"],
            },
        ],
    }
    path = tmp_path / "batch.yaml"

    def assert_invalid(payload, match):
        path.write_text(yaml.safe_dump(payload), encoding="utf-8")
        with pytest.raises(ValueError, match=match):
            load_batch(path)

    path.write_text(yaml.safe_dump(batch), encoding="utf-8")
    assert load_batch(path)["anatomy_session"] == "ses-01"

    invalid = json.loads(json.dumps(batch))
    invalid["anatomy_session"] = "ses-02"
    assert_invalid(invalid, "anatomy_session must be ses-01")

    invalid = json.loads(json.dumps(batch))
    invalid["sessions"][0]["has_t1"] = False
    assert_invalid(invalid, "ses-01 must record an available T1w source")

    invalid = json.loads(json.dumps(batch))
    invalid["sessions"][1]["has_t1"] = True
    assert_invalid(invalid, "after ses-01 must record has_t1=false")

    invalid = json.loads(json.dumps(batch))
    invalid["sessions"][1]["anatomy_source_session"] = "ses-02"
    assert_invalid(invalid, "use ses-01 as anatomy_source_session")

    invalid = json.loads(json.dumps(batch))
    invalid["sessions"][0]["runs"] = ["02"]
    assert_invalid(invalid, "must select run-01")


def test_attach_designs_updates_pending_batch_configs(tmp_path):
    data_root = tmp_path / "raw"
    candidate = _candidate(
        data_root / "scan_20250607_120000", "20250607120000000000", t1=True
    )
    batch_path = build_batch_plan(
        data_root=data_root,
        workdir=tmp_path / "workdirs" / "sub-05",
        subject="sub-05",
        candidates=[candidate],
        design_root=None,
        selected_runs=None,
        dataset_id="visual-study",
        authors=["Researcher"],
        freesurfer_subject="sub05",
    )
    design_root = tmp_path / "design"
    design_root.mkdir()
    design = np.zeros((1, 1, 332, 63), dtype=np.float32)
    for index in range(63):
        design[0, 0, index, index] = 1
    np.save(design_root / "ses-01_design.npy", design)
    batch = yaml.safe_load(batch_path.read_text())
    config = PipelineConfig.from_file(batch["sessions"][0]["config"])
    func = Path(config.data["outputs"]["bids_dir"]) / "sub-05" / "ses-01" / "func"
    func.mkdir(parents=True)
    bold = func / "sub-05_ses-01_task-visual_run-01_bold.nii.gz"
    bold.write_bytes(b"fixture")
    bold.with_name("sub-05_ses-01_task-visual_run-01_bold.json").write_text(
        json.dumps({"RepetitionTime": 1.5}), encoding="utf-8"
    )

    result = attach_designs(batch_path, design_root)
    assert not result["missing_sessions"]
    assert result["attached"][0]["status"] == "auto_verified"
    assert len(result["attached"][0]["events_written"]) == 1
    assert bold.with_name("sub-05_ses-01_task-visual_run-01_events.tsv").is_file()
    batch = yaml.safe_load(batch_path.read_text())
    config = PipelineConfig.from_file(batch["sessions"][0]["config"])
    assert not config.design_pending
    assert config.data["glm"]["drop_last_trs"] == 2
    assert config.data["beta_extraction"]["stimuli_per_run"] == 63
    assert config.data["beta_extraction"]["remove_every_n"] is None
    assert config.data["glm"]["design"]["path"].endswith(
        "ses-01_design.npy"
    )


def test_attach_design_accepts_dynamic_nonnegative_drop_and_rejects_conflict(tmp_path):
    data_root = tmp_path / "raw"
    candidate = _candidate(
        data_root / "scan_20250607_120000", "20250607120000000000", t1=True
    )
    batch_path = build_batch_plan(
        data_root=data_root,
        workdir=tmp_path / "workdirs" / "sub-05",
        subject="sub-05",
        candidates=[candidate],
        design_root=None,
        selected_runs=None,
        dataset_id="visual-study",
        authors=["Researcher"],
        freesurfer_subject="sub05",
    )
    design_root = tmp_path / "design"
    design_root.mkdir()
    design = np.zeros((1, 1, 331, 105), dtype=np.float32)
    for index in range(105):
        design[0, 0, index, index] = 1
    design_path = design_root / "ses-01.npy"
    np.save(design_path, design)

    result = attach_designs(batch_path, design_root)
    assert not result["rejected"]
    batch = yaml.safe_load(batch_path.read_text())
    config_path = Path(batch["sessions"][0]["config"])
    assert PipelineConfig.from_file(config_path).data["glm"]["drop_last_trs"] == 3

    invalid = np.zeros((1, 1, 335, 105), dtype=np.float32)
    for index in range(105):
        invalid[0, 0, index, index] = 1
    np.save(design_path, invalid)
    rejected = attach_designs(batch_path, design_root)
    assert rejected["rejected"][0]["status"] == "conflict"
    assert PipelineConfig.from_file(config_path).design_pending


def test_batch_manifest_rejects_manual_session_reordering(tmp_path):
    data_root = tmp_path / "raw"
    first = _candidate(
        data_root / "scan_20250607_120000", "20250607120000000000", t1=True
    )
    second = _candidate(
        data_root / "scan_20250608_120000", "20250608120000000000", t1=False
    )
    batch_path = build_batch_plan(
        data_root=data_root,
        workdir=tmp_path / "workdirs" / "sub-05",
        subject="sub-05",
        candidates=[first, second],
        design_root=None,
        selected_runs=None,
        dataset_id="visual-study",
        authors=["Researcher"],
        freesurfer_subject="sub05",
    )
    payload = yaml.safe_load(batch_path.read_text())
    payload["sessions"].reverse()
    batch_path.write_text(yaml.safe_dump(payload, sort_keys=False))
    import pytest

    with pytest.raises(ValueError, match="chronological"):
        load_batch(batch_path)


def test_run_batch_filters_sessions_and_passes_start_stage(
    tmp_path, monkeypatch
):
    data_root = tmp_path / "raw"
    candidates = [
        _candidate(
            data_root / f"scan_2025060{day}_120000",
            f"2025060{day}120000000000",
            t1=day == 7,
        )
        for day in (7, 8, 9)
    ]
    batch_path = _build_batch(tmp_path, candidates, "selected-run")
    confirm_batch(batch_path, "Reviewer")

    calls = []

    class FakeOrchestrator:
        def __init__(self, config):
            self.config = config

        def run(self, **kwargs):
            session = self.config.data["selection"]["sessions"][0]
            calls.append((session, kwargs))
            return kwargs["run_id"]

        def close(self):
            return None

    monkeypatch.setattr("fmri_pipeline.batch.Orchestrator", FakeOrchestrator)

    report = run_batch(
        batch_path,
        "project_func_surface",
        sessions=["ses-02", "01", "02"],
        start_stage="validate_design",
    )

    assert [session for session, _ in calls] == ["ses-01", "ses-02"]
    assert all(
        call == {
            "target_stage": "project_func_surface",
            "start_stage": "validate_design",
            "run_id": f"sub-05-{session}",
            "force_stage": None,
        }
        for session, call in calls
    )
    assert report["requested_sessions"] == ["ses-01", "ses-02"]
    assert report["start_stage"] == "validate_design"
    assert report["valid"]


def test_run_batch_rejects_invalid_selection_and_stage_boundaries(tmp_path):
    data_root = tmp_path / "raw"
    batch_path = _build_batch(
        tmp_path,
        [
            _candidate(
                data_root / "scan_20250607_120000",
                "20250607120000000000",
                t1=True,
            )
        ],
        "invalid-selection",
    )
    confirm_batch(batch_path, "Reviewer")

    with pytest.raises(ValueError, match="absent from the batch"):
        run_batch(batch_path, "validate_design", sessions=["02"])
    with pytest.raises(ValueError, match="occurs after target"):
        run_batch(
            batch_path,
            "validate_design",
            start_stage="project_func_surface",
        )
    with pytest.raises(ValueError, match="not selected"):
        run_batch(
            batch_path,
            "project_func_surface",
            start_stage="validate_design",
            force_stage="convert_bids",
        )
