"""Tests for bin/merge-virus-scores.py and bin/plot-heatmaps.py.

These pin the failures of the previous visualisation stage: it parsed score
file names as integers, so named samples broke it outright, and it joined the
peptide table to the z-scores on row position, so any library whose ids are
not 0..n-1 was silently misaligned.
"""

import importlib.util
from pathlib import Path

import pandas as pd
import pytest

pytest.importorskip("plotly")

REPO = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


merge = load_script("merge-virus-scores")
heatmaps = load_script("plot-heatmaps")


def write_id_map(tmp_path, samples):
    path = tmp_path / "sample_id_map.csv"
    pd.DataFrame({"sample_id": range(len(samples)), "sample_ID": samples}).to_csv(path, index=False)
    return path


def write_scores(tmp_path, sample, values):
    path = tmp_path / f"{sample}.scores.csv"
    pd.DataFrame({"Species": list(values), sample: list(values.values())}).to_csv(path, index=False)
    return path


def test_named_samples_merge_in_id_map_order(tmp_path):
    id_map = write_id_map(tmp_path, ["neg1", "80_1", "45_1"])
    files = [
        write_scores(tmp_path, "45_1", {"SARS": 3, "OC43": 1}),
        write_scores(tmp_path, "neg1", {"SARS": 0, "OC43": 0}),
        write_scores(tmp_path, "80_1", {"SARS": 5, "OC43": 2}),
    ]
    out = tmp_path / "merged.csv"
    assert merge.main(["--id-map", str(id_map), "--output", str(out), *map(str, files)]) == 0
    merged = pd.read_csv(out, index_col=0)
    assert list(merged.columns) == ["neg1", "80_1", "45_1"]
    assert merged.loc["SARS"].tolist() == [0, 5, 3]


def test_a_missing_score_file_is_an_error(tmp_path):
    id_map = write_id_map(tmp_path, ["neg1", "80_1"])
    files = [write_scores(tmp_path, "neg1", {"SARS": 0})]
    out = tmp_path / "merged.csv"
    assert merge.main(["--id-map", str(id_map), "--output", str(out), *map(str, files)]) == 1


def test_a_score_file_for_an_unknown_sample_is_an_error(tmp_path):
    id_map = write_id_map(tmp_path, ["neg1"])
    files = [write_scores(tmp_path, "neg1", {"SARS": 0}), write_scores(tmp_path, "stray", {"SARS": 1})]
    out = tmp_path / "merged.csv"
    assert merge.main(["--id-map", str(id_map), "--output", str(out), *map(str, files)]) == 1


def test_zscore_heatmap_joins_peptides_by_id_not_row_position(tmp_path):
    # Non-contiguous ids, deliberately listed in a different order from the matrix.
    peptides = pd.DataFrame(
        {
            "id": [907, 12, 4410],
            "Organism": ["virusA", "virusA", "virusB"],
            "Protein": ["spike", "spike", "nsp3"],
            "Prot_Start": [1, 21, 101],
            "peptide": ["AAA", "CCC", "DDD"],
        }
    )
    peptides.to_csv(tmp_path / "peptides.csv", index=False)
    zscores = pd.DataFrame(
        {"neg1": [0.1, 9.9, 0.2], "80_1": [7.7, 0.3, 0.4]},
        index=pd.Index([12, 907, 4410], name="peptide_id"),
    )
    zscores.to_csv(tmp_path / "z.csv")

    out = tmp_path / "z.html"
    code = heatmaps.main(
        ["zscores", "--zscore", str(tmp_path / "z.csv"), "--peptide-table",
         str(tmp_path / "peptides.csv"), "--output", str(out)]
    )
    assert code == 0
    html = out.read_text(encoding="utf-8")
    # Sample names come from the matrix, untouched.
    assert "neg1" in html and "80_1" in html
    # Labels carry real peptide ids, not positions within the group.
    assert "peptide 907" in html and "peptide 12" in html and "peptide 4410" in html


def test_zscore_heatmap_has_no_study_specific_caption_by_default(tmp_path):
    pd.DataFrame({"id": [1], "Organism": ["v"], "peptide": ["A"]}).to_csv(tmp_path / "p.csv", index=False)
    pd.DataFrame({"s": [1.0]}, index=pd.Index([1], name="peptide_id")).to_csv(tmp_path / "z.csv")
    out = tmp_path / "z.html"
    assert heatmaps.main(
        ["zscores", "--zscore", str(tmp_path / "z.csv"), "--peptide-table", str(tmp_path / "p.csv"),
         "--output", str(out)]
    ) == 0
    # Check the exact old caption: plotly.js, which is embedded in the file,
    # contains the word "Baseline" on its own.
    assert "B = Baseline E = Endline" not in out.read_text(encoding="utf-8")


def test_zscore_heatmap_with_no_shared_ids_is_an_error(tmp_path):
    pd.DataFrame({"id": [1], "Organism": ["v"], "peptide": ["A"]}).to_csv(tmp_path / "p.csv", index=False)
    pd.DataFrame({"s": [1.0]}, index=pd.Index([2], name="peptide_id")).to_csv(tmp_path / "z.csv")
    assert heatmaps.main(
        ["zscores", "--zscore", str(tmp_path / "z.csv"), "--peptide-table", str(tmp_path / "p.csv"),
         "--output", str(tmp_path / "z.html")]
    ) == 1
