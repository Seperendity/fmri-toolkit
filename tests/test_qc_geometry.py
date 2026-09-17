import nibabel as nib
import numpy as np
import pytest

from fmri_pipeline.qc.geometry import (
    GeometrySettings,
    combine_registration_review,
    compute_registration_geometry,
    geometry_review_status,
    load_registration_volumes,
)


def volumes():
    fixed = np.ones((20, 20, 20), dtype=np.float32)
    moving = fixed.copy()
    moving[:8] = 0
    wm = np.zeros_like(fixed)
    wm[7, 7:11, 7:11] = 1
    return fixed, moving, wm


def test_distances_use_physical_spacing_and_tolerance():
    fixed, moving, wm = volumes()
    settings = GeometrySettings(sample_step=1)
    isotropic = compute_registration_geometry(fixed, moving, wm, np.eye(4), settings)
    anisotropic = compute_registration_geometry(
        fixed, moving, wm, np.diag([3, 1, 1, 1]), settings
    )
    assert isotropic.metrics["wm_beyond_tolerance_fraction"] == 0
    assert anisotropic.metrics["wm_beyond_tolerance_fraction"] == 1
    assert anisotropic.metrics["wm_mean_distance_mm"] == 3
    region = anisotropic.regions[0]
    assert region["center_ras_mm"][0] == 21
    assert len(anisotropic.regions) <= 3
    assert geometry_review_status(anisotropic.metrics, 0.04) == "REVIEW"


def test_positive_intensity_scaling_does_not_change_geometry():
    fixed, moving, wm = volumes()
    settings = GeometrySettings(sample_step=1, tolerance_mm=0.5)
    a = compute_registration_geometry(fixed, moving, wm, np.eye(4), settings)
    b = compute_registration_geometry(fixed, moving * 13, wm, np.eye(4), settings)
    assert (
        a.metrics["wm_beyond_tolerance_fraction"]
        == b.metrics["wm_beyond_tolerance_fraction"]
    )
    np.testing.assert_array_equal(a.unsupported_wm, b.unsupported_wm)
    assert a.regions == b.regions
    aligned = compute_registration_geometry(fixed, fixed, wm, np.eye(4), settings)
    assert aligned.metrics["wm_beyond_tolerance_fraction"] == 0
    assert aligned.regions == []


@pytest.mark.parametrize(
    "problem", ["nan", "empty_bold", "empty_wm", "wrong_shape", "sheared_grid"]
)
def test_invalid_geometry_is_not_scored_as_good(problem):
    fixed, moving, wm = volumes()
    affine = np.eye(4)
    if problem == "nan":
        moving[1, 1, 1] = np.nan
    if problem == "empty_bold":
        moving[:] = 0
    if problem == "empty_wm":
        wm[:] = 0
    if problem == "wrong_shape":
        moving = moving[:-1]
    if problem == "sheared_grid":
        affine[0, 1] = 0.3
    with pytest.raises(ValueError):
        compute_registration_geometry(
            fixed, moving, wm, affine, GeometrySettings(sample_step=1)
        )


@pytest.mark.parametrize(
    "settings",
    [
        GeometrySettings(sample_step=0),
        GeometrySettings(sample_step=True),
        GeometrySettings(signal_fraction=np.nan),
        GeometrySettings(tolerance_mm=-1),
    ],
)
def test_invalid_settings(settings):
    with pytest.raises(ValueError):
        settings.validate()


def test_loader_rejects_same_shape_different_affine_and_unknown_units(tmp_path):
    paths = [tmp_path / (n + ".nii.gz") for n in ("t1", "bold", "wm")]
    for path, array in zip(paths, volumes()):
        image = nib.Nifti1Image(array, np.eye(4))
        image.header.set_xyzt_units("mm")
        nib.save(image, path)
    assert load_registration_volumes(*paths)[0].shape == (20, 20, 20)
    affine = np.eye(4)
    affine[0, 3] = 3
    image = nib.Nifti1Image(volumes()[1], affine)
    image.header.set_xyzt_units("mm")
    nib.save(image, paths[1])
    with pytest.raises(ValueError, match="physical grids"):
        load_registration_volumes(*paths)
    nib.save(nib.Nifti1Image(volumes()[1], np.eye(4)), paths[1])
    with pytest.raises(ValueError, match="millimetre units"):
        load_registration_volumes(*paths)


@pytest.mark.parametrize(
    "geometry,visual,expected",
    [
        ("NO_GEOMETRIC_FLAG", "PASS", "NO_FLAG"),
        ("REVIEW", "PASS", "REVIEW"),
        ("NO_GEOMETRIC_FLAG", "FAIL", "REVIEW"),
        ("NO_GEOMETRIC_FLAG", "ERROR", "REVIEW"),
        ("ERROR", "PASS", "REVIEW"),
        ("NOT_AVAILABLE", "PASS", "REVIEW"),
    ],
)
def test_combination_does_not_silently_release_missing_or_disagreeing_evidence(
    geometry, visual, expected
):
    assert combine_registration_review(geometry, visual) == expected


def test_threshold_and_score_validation():
    with pytest.raises(ValueError):
        geometry_review_status({"wm_beyond_tolerance_fraction": np.nan}, 0.04)
    with pytest.raises(ValueError):
        geometry_review_status({"wm_beyond_tolerance_fraction": 0.02}, 0)


def test_bounded_region_view_renders_without_modifying_inputs(tmp_path):
    from fmri_pipeline.qc.report import _plot_registration_geometry
    from PIL import Image

    fixed, moving, wm = volumes()
    original = moving.copy()
    result = compute_registration_geometry(
        fixed, moving, wm, np.eye(4), GeometrySettings(sample_step=1, tolerance_mm=0.5)
    )
    path = tmp_path / "region.svg"
    _plot_registration_geometry(fixed, moving, wm, result, path)
    with Image.open(path.with_suffix(".png")) as image:
        image.load()
        assert image.width > 500
    np.testing.assert_array_equal(moving, original)
    with pytest.raises(ValueError, match="out of range"):
        _plot_registration_geometry(fixed, moving, wm, result, path, region_index=99)


def test_report_contains_geometry_metrics_and_region_png(tmp_path):
    from test_config import minimal_config
    from fmri_pipeline.config import PipelineConfig
    from fmri_pipeline.qc.report import write_preprocessing_qc_report
    from pathlib import Path
    import json

    config = PipelineConfig.from_dict(minimal_config(tmp_path))
    root = Path(config.data["outputs"]["preproc_dir"]) / "sub-01/ses-01"
    fixed = np.ones((24, 24, 24), dtype=np.float32)
    moving = fixed.copy()
    moving[:12] = 0
    wm = np.zeros_like(fixed)
    wm[8:16, 8:16, 8:16] = 1
    for relative, volume in [
        ("anat_fieldmap/T1_brain.nii.gz", fixed),
        ("anat_fieldmap/T1_wmseg.nii.gz", wm),
        ("run-01/f_skip_stc_mc_fm_1vol.nii.gz", moving),
    ]:
        path = root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        im = nib.Nifti1Image(volume, np.eye(4))
        im.header.set_xyzt_units("mm")
        nib.save(im, path)
    bids = Path(config.data["outputs"]["bids_dir"]) / "sub-01/ses-01"
    for relative, volume in [
        ("anat/sub-01_ses-01_T1w.nii.gz", fixed),
        (
            "func/sub-01_ses-01_task-visual_run-01_bold.nii.gz",
            np.repeat(moving[..., None], 5, axis=3),
        ),
    ]:
        path = bids / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        image = nib.Nifti1Image(volume, np.eye(4))
        image.header.set_xyzt_units("mm")
        nib.save(image, path)
    write_preprocessing_qc_report(config, run_id="geometry-only", tasks=[], runs=["01"])
    qc = Path(config.data["outputs"]["qc_dir"])
    metrics = json.loads((qc / "preprocessing_visual_qc.json").read_text())
    assert (
        metrics["runs"]["01"]["registration_geometry"]["method"]
        == "wm_signal_support_v1"
    )
    assert list(qc.rglob("run-01-registration-geometry.png"))
    assert "Registration signal-support geometry" in (qc / "qc_report.html").read_text()
