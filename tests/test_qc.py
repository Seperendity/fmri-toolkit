import json
from pathlib import Path

import nibabel as nib
import numpy as np
import pytest

from fmri_pipeline.config import PipelineConfig
from fmri_pipeline.qc import (
    compute_framewise_displacement,
    compute_temporal_metrics,
    write_preprocessing_qc_report,
)
from test_config import minimal_config


def _save_nifti(path: Path, data: np.ndarray) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(data.astype(np.float32), np.eye(4)), path)
    return path


def _bold_data(shape=(6, 7, 8, 9)) -> np.ndarray:
    data = np.zeros(shape, dtype=np.float32)
    spatial = np.indices(shape[:3]).sum(axis=0).astype(np.float32)
    for volume in range(shape[3]):
        data[1:-1, 1:-1, 1:-1, volume] = (
            100.0
            + spatial[1:-1, 1:-1, 1:-1]
            + 2.0 * np.sin(volume / 2.0)
        )
    return data


def test_power_fd_uses_mcflirt_rotation_then_translation_columns(
    tmp_path: Path,
):
    parameters = np.array(
        [
            [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            [0.001, 0.0, 0.0, 1.0, 0.0, 0.0],
            [0.001, 0.0, 0.0, 1.0, 0.0, 0.0],
        ]
    )
    path = tmp_path / "motion.par"
    np.savetxt(path, parameters)

    fd, metrics, loaded = compute_framewise_displacement(path)

    assert loaded.shape == (3, 6)
    assert fd == pytest.approx([0.0, 1.05, 0.0])
    assert metrics["mean_fd_mm"] == pytest.approx(0.35)
    assert metrics["max_absolute_translation_mm"] == pytest.approx(1.0)
    assert metrics["max_absolute_rotation_degrees"] == pytest.approx(
        np.rad2deg(0.001)
    )


def test_temporal_metrics_record_nonfinite_values(tmp_path: Path):
    data = _bold_data()
    data[0, 0, 0, 0] = np.nan
    functional = _save_nifti(tmp_path / "bold.nii.gz", data)

    result = compute_temporal_metrics(functional, max_carpet_voxels=20)

    assert result.metrics["n_volumes"] == data.shape[3]
    assert result.metrics["mask_voxels"] > 10
    assert result.metrics["nonfinite_values"] == 1
    assert np.isfinite(result.metrics["median_tsnr"])
    assert result.dvars.shape == (data.shape[3] - 1,)
    assert result.carpet.shape[0] == 20


def test_visual_qc_report_is_self_contained_and_covers_preprocessing_stages(
    tmp_path: Path,
):
    data = minimal_config(tmp_path)
    config = PipelineConfig.from_dict(data)
    outputs = config.data["outputs"]
    subject = "sub-01"
    session = "ses-01"

    raw = (
        Path(outputs["bids_dir"])
        / subject
        / session
        / "func"
        / f"{subject}_{session}_task-visual_run-01_bold.nii.gz"
    )
    bold = _bold_data()
    _save_nifti(raw, bold)
    raw.with_name(raw.name[:-7] + ".json").write_text(
        json.dumps(
            {
                "RepetitionTime": 1.5,
                "PhaseEncodingDirection": "j-",
                "EffectiveEchoSpacing": 0.000275,
                "SliceTiming": [index / 8 for index in range(8)],
            }
        ),
        encoding="utf-8",
    )

    anatomy = (
        Path(outputs["preproc_dir"]) / subject / session / "anat_fieldmap"
    )
    t1 = np.zeros(bold.shape[:3], dtype=np.float32)
    t1[1:-1, 1:-1, 1:-1] = 500
    gm = np.zeros_like(t1)
    gm[1:-1, 1:-1, 1:-1] = 1
    wm = np.zeros_like(t1)
    wm[2:-2, 2:-2, 2:-2] = 1
    bids_t1 = (
        Path(outputs["bids_dir"])
        / subject
        / session
        / "anat"
        / f"{subject}_{session}_T1w.nii.gz"
    )
    _save_nifti(bids_t1, t1 + 20)
    _save_nifti(anatomy / "T1_brain.nii.gz", t1)
    _save_nifti(anatomy / "T1_gm_mask.nii.gz", gm)
    _save_nifti(anatomy / "T1_wmseg.nii.gz", wm)
    _save_nifti(anatomy / "fmap_mag_brain.nii.gz", t1)
    fieldmap = np.linspace(-20, 20, t1.size, dtype=np.float32).reshape(t1.shape)
    _save_nifti(anatomy / "fmap_rads.nii.gz", fieldmap)

    run_dir = Path(outputs["preproc_dir"]) / subject / session / "run-01"
    _save_nifti(run_dir / "f_skip_stc.nii.gz", bold + 0.2)
    _save_nifti(run_dir / "f_skip_stc_mc.nii.gz", bold + 0.4)
    motion = np.zeros((bold.shape[3], 6), dtype=np.float64)
    motion[:, 3] = np.linspace(0, 0.2, bold.shape[3])
    run_dir.mkdir(parents=True, exist_ok=True)
    np.savetxt(run_dir / "f_skip_stc_mc.nii.gz.par", motion)
    _save_nifti(
        run_dir / "f_skip_stc_mc_fm_epi_reg_1vol.nii.gz",
        bold[..., bold.shape[3] // 2],
    )
    _save_nifti(
        run_dir / "f_skip_stc_mc_fm_1vol.nii.gz",
        bold[..., bold.shape[3] // 2] + 0.5,
    )
    _save_nifti(run_dir / "f_skip_stc_mc_fm.nii.gz", bold + 0.5)
    _save_nifti(run_dir / "f_downsampled.nii.gz", bold + 0.5)

    outputs_written = write_preprocessing_qc_report(
        config,
        run_id="synthetic-qc",
        tasks=[
            {"stage": "preprocess_func", "status": "completed", "error": None},
            {"stage": "qc_report", "status": "running", "error": None},
        ],
        runs=["01"],
    )

    qc_dir = Path(outputs["qc_dir"])
    html_report = (qc_dir / "qc_report.html").read_text(encoding="utf-8")
    metrics = json.loads(
        (qc_dir / "preprocessing_visual_qc.json").read_text(encoding="utf-8")
    )
    summary = json.loads(
        (qc_dir / "qc_summary.json").read_text(encoding="utf-8")
    )
    assert qc_dir / "qc_report.html" in outputs_written
    assert [task["stage"] for task in summary["tasks"]] == ["preprocess_func"]
    assert "<td>qc_report</td>" not in html_report
    assert metrics["visual_review_required"] is True
    assert metrics["automatic_scientific_pass"] is None
    assert metrics["runs"]["01"]["motion"]["mean_fd_mm"] > 0
    assert metrics["runs"]["01"]["temporal"]["median_tsnr"] > 0
    assert "<svg" in html_report
    assert "Slice-timing correction" in html_report
    assert "Head motion and framewise displacement" in html_report
    assert "Distortion correction and EPI-to-T1 registration" in html_report
    assert "Temporal signals and carpet plot" in html_report
    assert "Visual review required" in html_report
    assert "src=\"http" not in html_report
