"""Tests for bin/validate-samplesheet.py."""

import importlib.util
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


validate = load_script("validate-samplesheet")


def write_sheet(tmp_path, rows):
    path = tmp_path / "samples.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def run(tmp_path, sheet, *extra):
    args = ["--samplesheet", str(sheet), "--output", str(tmp_path / "validated.csv"),
            "--id-map", str(tmp_path / "map.csv"), *extra]
    return validate.main(args)


SHEET = [
    {"sample_ID": "neg1", "control_status": "beads_only", "participant_ID": None, "fastq_filepath": "a.fq.gz"},
    {"sample_ID": "neg2", "control_status": "beads_only", "participant_ID": None, "fastq_filepath": "b.fq.gz"},
    {"sample_ID": "80_1", "control_status": "empirical", "participant_ID": "32C", "fastq_filepath": "c.fq.gz"},
    {"sample_ID": "80_2", "control_status": "empirical", "participant_ID": "32C", "fastq_filepath": "d.fq.gz"},
]


def test_sample_ids_follow_row_order(tmp_path):
    assert run(tmp_path, write_sheet(tmp_path, SHEET)) == 0
    mapping = pd.read_csv(tmp_path / "map.csv")
    assert mapping["sample_id"].tolist() == [0, 1, 2, 3]
    assert mapping["sample_ID"].tolist() == ["neg1", "neg2", "80_1", "80_2"]


def test_without_grouping_every_sample_is_its_own_group(tmp_path):
    assert run(tmp_path, write_sheet(tmp_path, SHEET)) == 0
    mapping = pd.read_csv(tmp_path / "map.csv")
    assert mapping["group"].tolist() == mapping["sample_ID"].tolist()


def test_missing_group_values_do_not_pool_independent_controls(tmp_path):
    """Two beads-only controls with no participant are not replicates of each other."""
    assert run(tmp_path, write_sheet(tmp_path, SHEET), "--grouping-column", "participant_ID") == 0
    mapping = pd.read_csv(tmp_path / "map.csv").set_index("sample_ID")
    assert mapping.loc["80_1", "group"] == mapping.loc["80_2", "group"] == "32C"
    assert mapping.loc["neg1", "group"] != mapping.loc["neg2", "group"]


def test_unknown_grouping_column_is_an_error(tmp_path):
    assert run(tmp_path, write_sheet(tmp_path, SHEET), "--grouping-column", "nope") == 1


def test_needs_two_beads_only_controls(tmp_path):
    rows = [dict(r, control_status="empirical") for r in SHEET]
    rows[0]["control_status"] = "beads_only"
    assert run(tmp_path, write_sheet(tmp_path, rows)) == 1


def test_duplicate_sample_names_are_rejected(tmp_path):
    rows = [dict(r) for r in SHEET]
    rows[3]["sample_ID"] = "80_1"
    assert run(tmp_path, write_sheet(tmp_path, rows)) == 1
