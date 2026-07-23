from pathlib import Path

from fmri_pipeline.bids_resolver import BidsResolver, parse_bids_file


def test_parse_and_query_bids_entities(tmp_path: Path):
    func = tmp_path / "sub-04" / "ses-01" / "func"
    func.mkdir(parents=True)
    bold = func / "sub-04_ses-01_task-visual_run-01_bold.nii.gz"
    bold.write_bytes(b"nifti")
    parsed = parse_bids_file(bold)
    assert parsed.entities["sub"] == "04"
    assert parsed.entities["run"] == "01"
    assert parsed.suffix == "bold"
    resolver = BidsResolver(tmp_path)
    assert resolver.query(
        subject="sub-04",
        session="ses-01",
        datatype="func",
        suffix="bold",
        task="visual",
        run="01",
    ) == [bold]
