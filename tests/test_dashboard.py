"""Tests for the dashboard steps.

The dashboard application used to live inside a Nextflow process as an escaped
Python string, so nothing could check it. These tests check that it is now a
real, parseable file, that the port is substituted, and that structure
placements follow the called hits rather than a second threshold.
"""

import ast
import importlib.util
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
ASSETS = REPO / "assets" / "streamlit"


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


structure_epitopes = load_script("structure-epitopes")
dashboard_bundle = load_script("dashboard-bundle")


def test_the_app_is_a_real_parseable_file():
    app = ASSETS / "app.py"
    source = app.read_text(encoding="utf-8")
    ast.parse(source)
    assert len(source.splitlines()) > 100
    # No Nextflow interpolation should have survived the extraction.
    assert "${" not in source


def test_the_app_can_be_kept_offline():
    source = (ASSETS / "app.py").read_text(encoding="utf-8")
    assert "PHIPSEQ_OFFLINE" in source


def write_inputs(tmp_path, pdb_id="6xr8"):
    peptides = pd.DataFrame(
        {
            "id": [10, 11, 12],
            "pdb_id": [pdb_id, pdb_id, ""],
            "Prot_Start": [101, 201, 301],
            "peptide": ["AAAACCCC", "DDDDEEEE", "FFFFGGGG"],
        }
    )
    peptides.to_csv(tmp_path / "peptides.csv", index=False)
    pd.DataFrame(
        {"s1": [True, False, True], "s2": [False, False, False]},
        index=pd.Index([10, 11, 12], name="peptide_id"),
    ).to_csv(tmp_path / "hits.csv")
    pd.DataFrame(
        {"s1": [9.0, 3.4999, 8.0], "s2": [0.1, 0.2, 0.3]},
        index=pd.Index([10, 11, 12], name="peptide_id"),
    ).to_csv(tmp_path / "z.csv")
    pdb_dir = tmp_path / "pdb"
    pdb_dir.mkdir()
    (pdb_dir / f"{pdb_id}.cif").write_text("data_stub\n", encoding="utf-8")
    return pdb_dir


def run_epitopes(tmp_path, pdb_dir):
    return structure_epitopes.main(
        ["--hits", str(tmp_path / "hits.csv"), "--zscore", str(tmp_path / "z.csv"),
         "--peptide-table", str(tmp_path / "peptides.csv"), "--pdb-dir", str(pdb_dir),
         "--structure-dir", str(tmp_path / "out_pdb"), "--output", str(tmp_path / "epitopes.csv"),
         "--summary-dir", str(tmp_path / "sum")]
    )


def test_placements_follow_called_hits(tmp_path):
    pdb_dir = write_inputs(tmp_path)
    assert run_epitopes(tmp_path, pdb_dir) == 0
    table = pd.read_csv(tmp_path / "epitopes.csv")
    # Peptide 10 is a hit in s1 and has a structure; 11 is not a hit; 12 has no
    # structure. Peptide 11 would have been excluded by a z-score rule too, but
    # the point is that the hit file decides.
    assert table["peptide_id"].tolist() == [10]
    assert table.loc[0, "sample"] == "s1"
    assert table.loc[0, "start"] == 101
    assert table.loc[0, "end"] == 101 + len("AAAACCCC") - 1


def test_referenced_structures_are_copied_for_offline_use(tmp_path):
    pdb_dir = write_inputs(tmp_path)
    assert run_epitopes(tmp_path, pdb_dir) == 0
    assert (tmp_path / "out_pdb" / "6xr8.cif").is_file()


def test_a_peptide_table_without_structures_is_not_an_error(tmp_path):
    pd.DataFrame({"id": [1], "peptide": ["AAAA"], "Prot_Start": [1]}).to_csv(
        tmp_path / "peptides.csv", index=False
    )
    pd.DataFrame({"s1": [True]}, index=pd.Index([1], name="peptide_id")).to_csv(tmp_path / "hits.csv")
    pd.DataFrame({"s1": [9.0]}, index=pd.Index([1], name="peptide_id")).to_csv(tmp_path / "z.csv")
    pdb_dir = tmp_path / "pdb"
    pdb_dir.mkdir()
    assert run_epitopes(tmp_path, pdb_dir) == 0
    assert pd.read_csv(tmp_path / "epitopes.csv").empty


def test_bundle_substitutes_the_port_and_copies_the_app(tmp_path):
    pdb_dir = write_inputs(tmp_path)
    assert run_epitopes(tmp_path, pdb_dir) == 0
    out = tmp_path / "bundle"
    code = dashboard_bundle.main(
        ["--assets", str(ASSETS), "--epitope-data", str(tmp_path / "epitopes.csv"),
         "--structure-dir", str(tmp_path / "out_pdb"), "--port", "8777",
         "--output-dir", str(out)]
    )
    assert code == 0
    launcher = (out / "deploy_streamlit.sh").read_text(encoding="utf-8")
    assert "8777" in launcher
    assert "__STREAMLIT_PORT__" not in launcher
    assert (out / "streamlit_app.py").is_file()
    assert (out / "data" / "epitope_data.csv").is_file()
    assert (out / "data" / "pdb_files" / "6xr8.cif").is_file()
    ast.parse((out / "streamlit_app.py").read_text(encoding="utf-8"))
