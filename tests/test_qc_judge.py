"""End-to-end tests for session-level QC judging on synthetic data."""

import csv
import json
from pathlib import Path

import nibabel as nib
import numpy as np

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.qc.decision import Verdict
from fmri_pipeline.qc.judge import judge_session


def minimal_config(tmp_path, runs):
    work = tmp_path / "work"
    return {
        "schema_version": 1,
        "dataset": {
            "id": "test",
            "input_type": "dicom",
            "root": str(tmp_path),
            "additional_sources": [],
        },
        "outputs": {
            "workdir": str(work),
            "bids_dir": str(work / "bids"),
            "preproc_dir": str(work / "preproc"),
            "glm_dir": str(work / "glm"),
            "surface_dir": str(work / "surface"),
            "masked_beta_dir": str(work / "masked"),
            "qc_dir": str(work / "qc"),
            "logs_dir": str(work / "logs"),
            "state_db": str(work / "state.sqlite"),
        },
        "selection": {
            "subjects": ["sub-01"],
            "sessions": ["ses-01"],
            "tasks": ["visual"],
            "runs": list(runs),
            "exclude": [],
        },
        "conversion": {
            "enabled": True,
            "overwrite": False,
            "command": "dcm2bids",
            "dcm2bids_config": str(work / "dcm.json"),
            "series_rules": [],
        },
        "anatomical": {
            "t1_selector": {"strategy": "same_session_first_valid"},
            "bet_fraction": 0.5,
            "wm_threshold": 0.5,
            "gm_threshold": 0.4,
        },
        "preprocessing": {
            "slice_timing": {"mode": "from_bids"},
            "dummy_scans": 0,
            "distortion_correction": "siemens_phasediff",
            "fieldmap_delta_te_ms": 2.46,
            "output_voxel_size": [2, 2, 2],
        },
        "glm": {
            "mode": "volume_first",
            "design": {
                "path": "/design.npy",
                "selected_run_indices": list(range(len(runs))),
                "drop_inactive_conditions": False,
            },
            "stimdur": 3.0,
            "drop_last_trs": 2,
            "options": {
                "wantlibrary": True,
                "wantglmdenoise": True,
                "wantfracridge": True,
            },
        },
        "freesurfer": {
            "mode": "existing",
            "subjects_dir": "/subjects",
            "subject_mapping": {"sub-01": "sub01"},
        },
        "surface": {
            "space": "fsaverage5",
            "smoothing_fwhm": 4.0,
            "mask": "/mask/{hemi}.mgz",
        },
        "beta_extraction": {
            "stimuli_per_run": 105,
            "remove_every_n": 21,
            "start_stim_idx": 0,
        },
        "execution": {
            "runner": "local",
            "max_cpus": 1,
            "max_memory_gb": 8,
            "overwrite": False,
        },
        "overrides": [],
        "review": {"parameters": {}, "notes": [], "candidates": []},
    }


def _seed_dataset(tmp_path, data, run_fd_values):
    """Create a fake preproc tree + visual QC payload for the given runs."""

    work = Path(data["outputs"]["workdir"])
    qc_dir = work / "qc"
    preproc_root = work / "preproc"
    qc_dir.mkdir(parents=True)
    runs_payload = {}
    rng = np.random.default_rng(13)
    for run, mean_fd in run_fd_values.items():
        run_dir = preproc_root / "sub-01" / "ses-01" / f"run-{run}"
        run_dir.mkdir(parents=True)
        volumes = 60
        bold_data = rng.normal(100.0, 5.0, size=(8, 8, 8, volumes)).astype(
            np.float32
        )
        if mean_fd is not None and mean_fd > 0.5:
            bold_data[..., 30] += 120.0
        nib.save(
            nib.Nifti1Image(bold_data, np.eye(4)),
            run_dir / "f_skip_stc_mc.nii.gz",
        )
        runs_payload[run] = {
            "motion": {
                "n_volumes": volumes,
                "mean_fd_mm": mean_fd,
                "fd_above_reference_percent": (
                    25.0 if (mean_fd or 0) > 0.5 else 1.0
                ),
            }
        }
    payload = {
        "schema_version": 1,
        "generated_at": "2026-08-21T00:00:00Z",
        "subject": "sub-01",
        "session": "ses-01",
        "runs": runs_payload,
    }
    (qc_dir / "preprocessing_visual_qc.json").write_text(json.dumps(payload))
    data["outputs"]["qc_dir"] = str(qc_dir)
    data["outputs"]["preproc_dir"] = str(preproc_root)
    return data


def test_judge_session_end_to_end(tmp_path):
    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    fd_by_run["04"] = 0.9
    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data = _seed_dataset(tmp_path, data, fd_by_run)
    config = PipelineConfig.from_dict(data)

    summary = judge_session(config, skip_visual=True)
    by_run = {record.run: record for record in summary.records}
    assert set(by_run) == set(fd_by_run)
    # Run 04 has injected motion: FD metrics high and a DVARS spike.
    assert by_run["04"].verdict in (Verdict.REVIEW, Verdict.FAIL)
    assert any("FD" in reason for reason in by_run["04"].reasons)
    assert by_run["01"].verdict is Verdict.PASS
    assert summary.counts()["PASS"] == 5

    csv_path = summary.output_dir / "qc_judge_summary.csv"
    with csv_path.open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 6
    row_04 = next(row for row in rows if row["run"] == "04")
    assert row_04["verdict"] in ("REVIEW", "FAIL")


def test_judge_caches_records_and_preserves_human_labels(tmp_path):
    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data = _seed_dataset(tmp_path, data, fd_by_run)
    config = PipelineConfig.from_dict(data)

    first = judge_session(config, skip_visual=True)
    record_path = first.output_dir / "run-02.json"
    record = first.records[1]
    record.human_label = "pass"
    record.human_reviewer = "expert"
    record.save(record_path)

    second = judge_session(config, skip_visual=True)
    cached = {item.run: item for item in second.records}
    assert cached["02"].human_label == "pass"

    third = judge_session(config, skip_visual=True, force=True)
    forced = {item.run: item for item in third.records}
    assert forced["02"].human_label == "pass"
    assert forced["02"].provenance != {}


def test_judge_flags_missing_preproc_output_as_fail(tmp_path):
    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data = _seed_dataset(tmp_path, data, fd_by_run)
    # Remove one run's motion-corrected BOLD.
    missing = (
        Path(data["outputs"]["workdir"]) / "preproc" / "sub-01" / "ses-01"
        / "run-05" / "f_skip_stc_mc.nii.gz"
    )
    missing.unlink()
    config = PipelineConfig.from_dict(data)

    summary = judge_session(config, skip_visual=True)
    by_run = {record.run: record for record in summary.records}
    assert by_run["05"].metrics["stddvars_above_threshold_percent"] is None
    assert by_run["05"].verdict is Verdict.FAIL


def test_judge_honors_custom_anomaly_z_threshold(tmp_path):
    """qc_judge.anomaly_z_threshold must reach the anomaly detector."""

    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data = _seed_dataset(tmp_path, data, fd_by_run)
    config = PipelineConfig.from_dict(data)

    baseline = judge_session(config, skip_visual=True)
    by_baseline = {record.run: record for record in baseline.records}
    assert by_baseline["01"].verdict is Verdict.PASS

    # Any threshold below zero flags every finite metric (robust z >= 0),
    # so run 01 flips PASS -> REVIEW purely through this setting.
    summary = judge_session(
        config, skip_visual=True, force=True, anomaly_z_threshold=-1.0
    )
    by_run = {record.run: record for record in summary.records}
    assert (
        by_run["01"].provenance["anomaly_z_threshold"] == -1.0
    )
    assert by_run["01"].verdict is Verdict.REVIEW
    assert any(
        "relative outlier" in reason for reason in by_run["01"].reasons
    )


def test_judge_with_visual_agent_injection(tmp_path):
    from fmri_pipeline.qc.decision import CheckpointVerdict, VisualFinding

    fd_by_run = {f"{index:02d}": 0.08 for index in range(1, 7)}
    data = minimal_config(tmp_path, runs=list(fd_by_run))
    data = _seed_dataset(tmp_path, data, fd_by_run)
    config = PipelineConfig.from_dict(data)

    calls = []

    def fake_agent(context):
        calls.append(context["run"])
        return [
            VisualFinding(
                checkpoint="bold_to_t1",
                verdict=CheckpointVerdict.REVIEW,
                confidence=0.76,
                reason="possible misalignment",
                model="fake-model",
            )
        ]

    summary = judge_session(config, visual_agent=fake_agent)
    assert sorted(calls) == sorted(fd_by_run)
    flagged = [item for item in summary.records if item.verdict is not Verdict.PASS]
    assert flagged, "visual REVIEW must escalate at least one run"
    for record in flagged:
        assert any("bold_to_t1" in reason for reason in record.reasons)
