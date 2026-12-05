"""Tests for the IEDB index, match and annotate scripts.

The fixtures in tests/data keep the real export's two-row header, contain
epitopes planted inside known peptides, and include the kinds of entries the
real export has that are not plain sequences.
"""

import csv
import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "tests" / "data"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


iedb_index = load_script("iedb-index")
iedb_match = load_script("iedb-match")
iedb_annotate = load_script("iedb-annotate")


def build_index(tmp_path, source=DATA / "iedb_subset.tsv", min_length=8, max_length=35):
    out = tmp_path / "epitopes.tsv.gz"
    stats = tmp_path / "stats.json"
    code = iedb_index.main(
        ["--iedb-tsv", str(source), "--output", str(out), "--stats", str(stats),
         "--min-length", str(min_length), "--max-length", str(max_length)]
    )
    return code, out, stats


def test_columns_are_found_by_name_in_the_real_header():
    name_col, organism_col, width = iedb_index.locate_columns(DATA / "iedb_subset.tsv")
    assert (name_col, organism_col, width) == (2, 13, 32)


def test_columns_are_found_wherever_they_are(tmp_path):
    """Moving the columns must not change which column is read."""
    blocks = ["Reference", "Epitope", "Assay", "Epitope"]
    fields = ["IRI", "Source Organism", "Method", "Name"]
    path = tmp_path / "shuffled.tsv"
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows([blocks, fields, ["r1", "Virus A", "m", "ACDEFGHIK"]])
    assert iedb_index.locate_columns(path)[:2] == (3, 1)

    code, out, _ = build_index(tmp_path, source=path)
    assert code == 0
    index = pd.read_csv(out, sep="\t")
    assert index.loc[0, "epitope"] == "ACDEFGHIK"
    assert index.loc[0, "source_organisms"] == "Virus A"


def test_an_export_without_the_organism_column_is_an_error(tmp_path):
    code, _, _ = build_index(tmp_path, source=DATA / "iedb_malformed.tsv")
    assert code == 1


def test_entries_that_are_not_plain_sequences_are_dropped(tmp_path):
    code, out, stats = build_index(tmp_path)
    assert code == 0
    epitopes = set(pd.read_csv(out, sep="\t")["epitope"])
    assert not any("+" in e or "(" in e or "HTTP" in e for e in epitopes)
    assert json.loads(stats.read_text())["dropped_not_a_plain_sequence"] >= 2


def test_length_range_is_applied(tmp_path):
    code, out, _ = build_index(tmp_path, min_length=12, max_length=14)
    assert code == 0
    lengths = pd.read_csv(out, sep="\t")["length"]
    assert lengths.between(12, 14).all()


def test_every_planted_epitope_is_found_in_its_peptide(tmp_path):
    code, index, _ = build_index(tmp_path)
    assert code == 0
    matches = tmp_path / "matches.tsv.gz"
    summary = tmp_path / "summary.tsv.gz"
    assert iedb_match.main(
        ["--index", str(index), "--peptide-table", str(DATA / "peptide_table_subset.csv"),
         "--matches", str(matches), "--summary", str(summary)]
    ) == 0

    found = pd.read_csv(matches, sep="\t")
    pairs = set(zip(found["peptide_id"], found["epitope_sequence"]))
    planted = pd.read_csv(DATA / "iedb_planted.csv")
    missing = [
        (row.peptide_id, row.epitope)
        for row in planted.itertuples()
        if (row.peptide_id, row.epitope) not in pairs
    ]
    assert not missing, f"planted epitopes not recovered: {missing}"

    per_peptide = pd.read_csv(summary, sep="\t").set_index("peptide_id")
    for row in planted.itertuples():
        assert not per_peptide.loc[row.peptide_id, "is_novel"]


def test_find_matches_reports_every_occurrence():
    epitopes = {"ACDEFGHI": "x", "CDEFGHIK": "y"}
    hits = iedb_match.find_matches("ACDEFGHIKL", epitopes, [8])
    assert hits == [("ACDEFGHI", 0, 8), ("CDEFGHIK", 1, 9)]


def write_annotate_inputs(tmp_path, sample="s1"):
    peptides = pd.DataFrame(
        {"id": [10, 11, 12], "Organism": ["A", "B", "C"], "peptide": ["P", "Q", "R"]}
    )
    peptides.to_csv(tmp_path / "peptides.csv", index=False)
    pd.DataFrame(
        {sample: [5.0, 0.2, 4.0]}, index=pd.Index([10, 11, 12], name="peptide_id")
    ).to_csv(tmp_path / "z.csv")
    pd.DataFrame({"id": [10, 11, 12], sample: [True, False, True]}).to_csv(
        tmp_path / "hits.csv", index=False
    )
    pd.DataFrame(
        {
            "peptide_id": [10, 11, 12],
            "peptide_sequence": ["P", "Q", "R"],
            "num_epitope_matches": [2, 0, 0],
            "num_distinct_epitopes": [2, 0, 0],
            "longest_match_length": [9, 0, 0],
            "is_novel": [False, True, True],
        }
    ).to_csv(tmp_path / "summary.tsv", sep="\t", index=False)
    pd.DataFrame(
        {
            "peptide_id": [10, 10],
            "epitope_sequence": ["AAAAAAAA", "CCCCCCCCC"],
            "start_position": [0, 3],
            "end_position": [8, 12],
            "epitope_length": [8, 9],
            "epitope_source_organisms": ["A", "A"],
        }
    ).to_csv(tmp_path / "matches.tsv", sep="\t", index=False)


def annotate(tmp_path, sample="s1"):
    return iedb_annotate.main(
        ["--sample", sample, "--hits", str(tmp_path / "hits.csv"), "--zscore", str(tmp_path / "z.csv"),
         "--summary", str(tmp_path / "summary.tsv"), "--matches", str(tmp_path / "matches.tsv"),
         "--peptide-table", str(tmp_path / "peptides.csv"), "--output-dir", str(tmp_path / "out")]
    )


def test_hit_status_comes_from_the_hit_file(tmp_path):
    write_annotate_inputs(tmp_path)
    assert annotate(tmp_path) == 0
    annotated = pd.read_csv(tmp_path / "out" / "s1_annotated_peptides.csv").set_index("peptide_id")
    assert annotated["is_hit"].to_dict() == {10: True, 11: False, 12: True}
    assert "is_significant" not in annotated.columns
    assert "has_virus_hit" not in annotated.columns

    significant = pd.read_csv(tmp_path / "out" / "s1_significant_epitopes.csv")
    assert set(significant["peptide_id"]) == {10}

    novel = pd.read_csv(tmp_path / "out" / "s1_novel_peptides.csv")
    assert set(novel["peptide_id"]) == {11, 12}


def test_a_sample_missing_from_the_zscores_is_an_error(tmp_path):
    write_annotate_inputs(tmp_path)
    pd.DataFrame({"other": [1.0]}, index=pd.Index([10], name="peptide_id")).to_csv(tmp_path / "z.csv")
    assert annotate(tmp_path) == 1


def test_a_hit_file_for_another_sample_is_an_error(tmp_path):
    write_annotate_inputs(tmp_path, sample="s1")
    pd.DataFrame({"id": [10], "s2": [True]}).to_csv(tmp_path / "hits.csv", index=False)
    assert annotate(tmp_path) == 1
