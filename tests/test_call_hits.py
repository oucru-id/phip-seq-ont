"""Tests for bin/call-hits.py."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parents[1]


def load_script(name):
    spec = importlib.util.spec_from_file_location(name.replace("-", "_"), REPO / "bin" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


call_hits = load_script("call-hits")


@pytest.fixture
def zscores(tmp_path):
    rng = np.random.default_rng(7)
    frame = pd.DataFrame(
        rng.normal(0.0, 1.0, size=(200, 3)),
        index=pd.Index(range(1000, 1200), name="peptide_id"),
        columns=["neg1", "subj1", "subj2"],
    )
    # Plant clear enrichment in two samples.
    frame.loc[1000:1009, "subj1"] = 8.0
    frame.loc[1010:1014, "subj2"] = 6.0
    # One peptide that clears FDR but not a high z-score threshold.
    frame.loc[1015, "subj2"] = 3.4
    path = tmp_path / "data_zscore.csv"
    frame.to_csv(path)
    return frame, path


def run(path, tmp_path, **options):
    args = ["--zscore", str(path), "--output-dir", str(tmp_path / "out"),
            "--per-sample-dir", str(tmp_path / "hits")]
    for key, value in options.items():
        args += [f"--{key.replace('_', '-')}", str(value)]
    assert call_hits.main(args) == 0
    hits = pd.read_csv(tmp_path / "out" / "significant_hits.csv", index_col=0)
    adjusted = pd.read_csv(tmp_path / "out" / "adjusted_pvalues.csv", index_col=0)
    return hits, adjusted


def test_adjusted_pvalues_match_statsmodels_bh(zscores, tmp_path):
    frame, path = zscores
    _, adjusted = run(path, tmp_path, rule="fdr")
    for sample in frame.columns:
        p = 1.0 - norm.cdf(frame[sample].to_numpy())
        _, expected, _, _ = multipletests(p, method="fdr_bh")
        np.testing.assert_allclose(adjusted[sample].to_numpy(), expected, rtol=1e-12)


def test_rules_are_nested(zscores, tmp_path):
    """fdr_and_zscore is exactly the intersection of the other two rules."""
    _, path = zscores
    by_fdr, _ = run(path, tmp_path / "a", rule="fdr", fdr_alpha=0.05)
    by_z, _ = run(path, tmp_path / "b", rule="zscore", zscore_threshold=3.5)
    both, _ = run(path, tmp_path / "c", rule="fdr_and_zscore", fdr_alpha=0.05, zscore_threshold=3.5)
    pd.testing.assert_frame_equal(both, by_fdr & by_z)


def test_planted_enrichment_is_called_and_controls_are_not(zscores, tmp_path):
    _, path = zscores
    hits, _ = run(path, tmp_path, rule="fdr_and_zscore")
    assert hits.loc[1000:1009, "subj1"].all()
    assert hits.loc[1010:1014, "subj2"].all()
    assert hits["neg1"].sum() == 0


def test_zscore_threshold_is_inclusive(tmp_path):
    frame = pd.DataFrame({"s": [3.5, 3.4999, 10.0]}, index=pd.Index([1, 2, 3], name="peptide_id"))
    path = tmp_path / "z.csv"
    frame.to_csv(path)
    hits, _ = run(path, tmp_path, rule="zscore", zscore_threshold=3.5)
    assert hits["s"].tolist() == [True, False, True]


def test_per_sample_files_are_named_after_samples(zscores, tmp_path):
    frame, path = zscores
    run(path, tmp_path, rule="fdr_and_zscore")
    written = sorted(p.stem for p in (tmp_path / "hits").glob("*.csv"))
    assert written == sorted(frame.columns)
    one = pd.read_csv(tmp_path / "hits" / "subj1.csv")
    assert list(one.columns) == ["id", "subj1"]
    assert one["id"].tolist() == frame.index.tolist()


def test_missing_zscores_are_left_out_of_the_correction(tmp_path):
    frame = pd.DataFrame(
        {"s": [8.0, np.nan, 0.1, -1.0]}, index=pd.Index([1, 2, 3, 4], name="peptide_id")
    )
    path = tmp_path / "z.csv"
    frame.to_csv(path)
    hits, adjusted = run(path, tmp_path, rule="fdr")
    assert np.isnan(adjusted.loc[2, "s"])
    assert hits.loc[1, "s"]
    assert not hits.loc[2, "s"]


def write_groups(tmp_path, groups):
    rows = [{"sample_id": i, "sample_ID": s, "group": g}
            for i, (s, g) in enumerate(groups.items())]
    path = tmp_path / "sample_id_map.csv"
    pd.DataFrame(rows).to_csv(path, index=False)
    return path


def test_concordance_keeps_only_hits_seen_in_every_replicate(tmp_path):
    frame = pd.DataFrame(
        {
            "rep1": [5.0, 5.0, 0.0, 5.0],
            "rep2": [5.0, 0.0, 0.0, 5.0],
            "solo": [5.0, 0.0, 0.0, 0.0],
        },
        index=pd.Index([1, 2, 3, 4], name="peptide_id"),
    )
    zpath = tmp_path / "z.csv"
    frame.to_csv(zpath)
    groups = write_groups(tmp_path, {"rep1": "subject", "rep2": "subject", "solo": "other"})
    hits, _ = run(
        zpath, tmp_path, rule="zscore", zscore_threshold=3.5, sample_groups=groups,
    )
    # Without the flag nothing is filtered.
    assert hits.loc[2, "rep1"]

    args = ["--zscore", str(zpath), "--rule", "zscore", "--zscore-threshold", "3.5",
            "--output-dir", str(tmp_path / "c"), "--per-sample-dir", str(tmp_path / "ch"),
            "--sample-groups", str(groups), "--require-concordance"]
    assert call_hits.main(args) == 0
    concordant = pd.read_csv(tmp_path / "c" / "significant_hits.csv", index_col=0)
    # Peptide 1 and 4 are hits in both replicates; peptide 2 only in rep1.
    assert concordant["rep1"].tolist() == [True, False, False, True]
    assert concordant["rep2"].tolist() == [True, False, False, True]
    # A sample with no replicate is left alone.
    assert concordant["solo"].tolist() == [True, False, False, False]


def test_concordance_requires_groups(zscores, tmp_path):
    _, path = zscores
    code = call_hits.main(
        ["--zscore", str(path), "--require-concordance", "--output-dir", str(tmp_path)]
    )
    assert code == 1


def test_rejects_alpha_out_of_range(zscores, tmp_path):
    _, path = zscores
    code = call_hits.main(
        ["--zscore", str(path), "--fdr-alpha", "0", "--output-dir", str(tmp_path)]
    )
    assert code == 1
