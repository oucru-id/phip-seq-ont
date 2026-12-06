#!/usr/bin/env python3
"""Validate the hit-calling and virus-score steps against published data.

The example data in this repository is far too shallow to judge a hit rule:
the z-score rule reports hundreds of hits per sample from single-digit read
counts, and edgeR correctly reports none. Shrock et al., Science 2020
(doi:10.1126/science.abd4250, CC BY 4.0) published VirScan z-scores at real
depth, with each sample labelled COVID-19 positive or negative and sequenced
in duplicate, which is exactly what is needed to choose between the rules.

Inputs, from the paper's supplementary materials:

  table S1  the coronavirus library: peptide sequences, organism, protein
  table S4  z-scores, IgG, coronavirus library (S4.id is S1's row index)
  table S3  sample labels and the two replicate column names per sample

This imports bin/call-hits.py and bin/virus-score.py and runs the pipeline's
own functions, so what is measured is the code that ships, not a copy of it.
The data enters at the hit-calling stage, so alignment and z-score computation
are not exercised; the reads are Illumina, not nanopore.

The question it answers: with which rule does the SARS-CoV-2 virus score
separate positives from negatives? Negatives are pre-pandemic and should carry
seasonal coronavirus responses but no SARS-CoV-2 response, so the SARS-CoV-2
score is the discriminating signal.
"""

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
SARS2 = "SARSCoV2"

# Short names for the organisms in the coronavirus library, so the Species
# column reads like the rest of this pipeline.
ORGANISM_SHORT = {
    "Severe acute respiratory syndrome coronavirus 2": SARS2,
    "Severe acute respiratory syndrome-related coronavirus": "SARS",
    "Middle East respiratory syndrome-related coronavirus": "MERS",
    "Human coronavirus 229E (HCoV-229E)": "229E",
    "Human coronavirus HKU1 (isolate N2) (HCoV-HKU1)": "HKU1",
    "Human coronavirus NL63 (HCoV-NL63)": "NL63",
    "Human coronavirus OC43 (HCoV-OC43)": "OC43",
    "Human SARS coronavirus (SARS-CoV) (Severe acute respiratory syndrome coronavirus)": "SARS",
    "Bat coronavirus HKU3 (BtCoV) (SARS-like coronavirus HKU3)": "batSL_HKU3",
    "Bat coronavirus Rp3/2004 (BtCoV/Rp3/2004) (SARS-like coronavirus Rp3)": "batSL_Rp3",
    "Bat coronavirus 279/2005 (BtCoV) (BtCoV/279/2005)": "batSL_279",
}


def load_script(name):
    spec = importlib.util.spec_from_file_location(
        name.replace("-", "_"), REPO / "bin" / f"{name}.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


call_hits = load_script("call-hits")
virus_score = load_script("virus-score")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--supplement-dir", required=True, help="Directory holding the Shrock tables")
    parser.add_argument("--outdir", required=True, help="Where the prepared inputs and results go")
    parser.add_argument("--zscore-threshold", type=float, default=3.5)
    parser.add_argument("--fdr-alpha", type=float, default=0.05)
    parser.add_argument("--epitope-len", type=int, default=7)
    parser.add_argument(
        "--score-threshold",
        type=int,
        default=1,
        help="SARS-CoV-2 virus score at or above which a sample is called positive",
    )
    parser.add_argument("--limit-samples", type=int, default=None, help="Use only the first N samples")
    return parser.parse_args(argv)


def build_inputs(supplement, outdir, limit):
    """Assemble a peptide table, a z-score matrix and labels."""
    s1 = pd.read_excel(supplement / "abd4250_table_s1.xlsx")
    s4 = pd.read_csv(supplement / "abd4250_table_s4.gz", compression="gzip", low_memory=False)
    labels = pd.read_excel(supplement / "abd4250_table_s3.xlsx", sheet_name="IgG_56mer_20mer_vir3")

    s1 = s1.rename(columns={"Unnamed: 0": "id", "Organsim": "organism_full"})
    s4["id"] = s4["id"].astype(int)

    library = s1[s1["id"].isin(set(s4["id"]))].copy()
    library["Species"] = library["organism_full"].map(ORGANISM_SHORT).fillna(library["organism_full"])
    library["Organism"] = library["Species"].astype(str) + "_" + library["Protein name"].astype(str)
    library["Entry"] = library["Protein ID"].astype(str)
    library["peptide"] = library["Peptide sequence"].astype(str).str.strip().str.upper()
    library["Protein"] = library["Protein name"].astype(str)
    library["Prot_Start"] = pd.to_numeric(library["Start position"], errors="coerce")
    peptides = library[
        ["id", "Species", "Organism", "Entry", "peptide", "Protein", "Prot_Start", "Library type"]
    ]

    print(f"[benchmark] library: {len(peptides):,} peptides present in the z-scores")
    print("  by library type:", peptides["Library type"].value_counts().to_dict())
    print("  by species:     ", peptides["Species"].value_counts().to_dict())

    # Keep only samples whose two replicate columns are both present.
    columns = set(s4.columns)
    usable = labels[labels["rep_1"].isin(columns) & labels["rep_2"].isin(columns)].copy()
    usable["Sample"] = usable["Sample"].astype(str)
    usable = usable.drop_duplicates(subset="Sample")
    if limit:
        # Take from both classes, so a shortened run can still be evaluated.
        per_class = max(1, limit // usable["COVID19_status"].nunique())
        usable = (
            usable.groupby("COVID19_status", group_keys=False)
            .apply(lambda block: block.head(per_class))
            .reset_index(drop=True)
        )
    print(f"[benchmark] samples: {len(usable):,}; "
          f"{usable['COVID19_status'].value_counts().to_dict()}")

    # One column per replicate, named <sample>__rep1 / __rep2, so the
    # concordance rule has real replicates to work with.
    zscores = s4.set_index("id")
    frames, id_rows = {}, []
    for position, row in enumerate(usable.itertuples(index=False)):
        for replicate, source in ((1, row.rep_1), (2, row.rep_2)):
            name = f"{row.Sample}__rep{replicate}"
            frames[name] = pd.to_numeric(zscores[source], errors="coerce")
            id_rows.append({"sample_id": len(id_rows), "sample_ID": name, "group": row.Sample})
    matrix = pd.DataFrame(frames)
    matrix.index.name = "peptide_id"
    id_map = pd.DataFrame(id_rows)

    truth = usable[["Sample", "COVID19_status"]].rename(
        columns={"Sample": "sample", "COVID19_status": "status"}
    )
    if "Hospitalized" in usable.columns:
        truth["hospitalized"] = usable["Hospitalized"].to_numpy()

    outdir.mkdir(parents=True, exist_ok=True)
    peptides.to_csv(outdir / "peptide_table.csv", index=False)
    matrix.to_csv(outdir / "zscore.csv")
    id_map.to_csv(outdir / "sample_id_map.csv", index=False)
    truth.to_csv(outdir / "truth.csv", index=False)
    print(f"[benchmark] wrote inputs to {outdir}: "
          f"{matrix.shape[0]:,} peptides x {matrix.shape[1]:,} replicate columns")
    return peptides, matrix, id_map, truth


def hits_for(matrix, rule, alpha, threshold, id_map=None, concordance=False):
    """Call hits with the pipeline's own logic."""
    from scipy.stats import norm

    p_values = pd.DataFrame(
        1.0 - norm.cdf(matrix.to_numpy(dtype=float)),
        index=matrix.index,
        columns=matrix.columns,
    )
    adjusted = p_values.apply(call_hits.benjamini_hochberg)
    by_fdr = adjusted <= alpha
    by_z = matrix >= threshold
    hits = {"fdr": by_fdr, "zscore": by_z, "fdr_and_zscore": by_fdr & by_z}[rule]

    discordant = 0
    if concordance:
        groups = {}
        for row in id_map.itertuples(index=False):
            groups.setdefault(str(row.group), []).append(str(row.sample_ID))
        hits, discordant = call_hits.apply_concordance(hits, groups)
    return hits, discordant


SEASONAL = ("229E", "HKU1", "NL63", "OC43")


def sars2_specific_peptides(peptides, epitope_len):
    """SARS-CoV-2 peptides sharing no k-mer with a seasonal coronavirus.

    Pre-pandemic samples carry antibodies that cross-react with SARS-CoV-2
    peptides conserved across coronaviruses, which is a central finding of
    this paper. A score over all SARS-CoV-2 peptides therefore cannot be
    expected to separate positives from negatives, whereas one restricted to
    the peptides unique to SARS-CoV-2 should. The same k-mer sharing test the
    virus score uses decides what counts as unique.
    """
    seasonal_mers = set()
    for peptide in peptides.loc[peptides["Species"].isin(SEASONAL), "peptide"]:
        seasonal_mers |= virus_score.kmers(peptide, epitope_len)

    sars2 = peptides[peptides["Species"] == SARS2]
    keep = {
        row.id
        for row in sars2.itertuples(index=False)
        if virus_score.kmers(row.peptide, epitope_len).isdisjoint(seasonal_mers)
    }
    print(
        f"[benchmark] of {len(sars2):,} SARS-CoV-2 peptides, {len(keep):,} share no "
        f"{epitope_len}-mer with any seasonal coronavirus peptide "
        f"({len(seasonal_mers):,} seasonal k-mers)"
    )
    return keep


def specific_hit_counts(hits, specific_ids, id_map):
    """Hits per sample, restricted to the SARS-CoV-2-specific peptides."""
    representative = id_map.sort_values("sample_id").drop_duplicates(subset="group")
    rows = [i for i in hits.index if i in specific_ids]
    block = hits.loc[rows]
    return pd.Series(
        {
            str(row.group): int(block[str(row.sample_ID)].sum())
            for row in representative.itertuples(index=False)
        },
        name="sars2_score",
    )


def sars2_scores(hits, peptides, id_map, epitope_len):
    """SARS-CoV-2 virus score per sample, from the first replicate of each."""
    merged_index = ["id", "Species", "Organism", "Entry", "peptide"]
    library = peptides[merged_index]
    representative = (
        id_map.sort_values("sample_id").drop_duplicates(subset="group")
    )

    scores = {}
    for row in representative.itertuples(index=False):
        column = str(row.sample_ID)
        series = hits[column]
        series.index.name = "id"
        merged = pd.merge(library, series.rename("hit").reset_index(), on="id").set_index(merged_index)
        result = virus_score.calc_virus_scores(merged["hit"], "Species", epitope_len)
        scores[str(row.group)] = int(result.get(SARS2, 0))
    return pd.Series(scores, name="sars2_score")


def auc(positive, negative):
    """Area under the ROC curve, by rank, with ties shared."""
    combined = pd.concat([pd.Series(positive), pd.Series(negative)])
    ranks = combined.rank()
    n_pos, n_neg = len(positive), len(negative)
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    rank_sum = ranks.iloc[:n_pos].sum()
    return (rank_sum - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)


def best_cutoff(positive, negative):
    """The score cutoff maximising sensitivity + specificity - 1 (Youden's J).

    A fixed cutoff of one hit is useless here, because every sample has at
    least one, so the honest summary is the best achievable split and how good
    it is.
    """
    candidates = sorted(set(positive) | set(negative))
    best = (float("-inf"), None, float("nan"), float("nan"))
    for cutoff in candidates:
        sensitivity = (positive >= cutoff).mean()
        specificity = (negative < cutoff).mean()
        youden = sensitivity + specificity - 1
        if youden > best[0]:
            best = (youden, cutoff, sensitivity, specificity)
    return best


def evaluate(scores, truth, score_threshold):
    merged = truth.set_index("sample").join(scores, how="inner")
    merged["called"] = merged["sars2_score"] >= score_threshold
    positive = merged[merged["status"] == "positive"]
    negative = merged[merged["status"] == "negative"]

    sensitivity = positive["called"].mean() if len(positive) else float("nan")
    specificity = (~negative["called"]).mean() if len(negative) else float("nan")
    youden, cutoff, best_sens, best_spec = best_cutoff(
        positive["sars2_score"], negative["sars2_score"]
    )
    return {
        "n_positive": int(len(positive)),
        "n_negative": int(len(negative)),
        "sensitivity_at_fixed_cutoff": round(float(sensitivity), 4),
        "specificity_at_fixed_cutoff": round(float(specificity), 4),
        "fixed_cutoff": score_threshold,
        "best_cutoff": None if cutoff is None else int(cutoff),
        "sensitivity": round(float(best_sens), 4),
        "specificity": round(float(best_spec), 4),
        "auc": round(float(auc(positive["sars2_score"], negative["sars2_score"])), 4),
        "median_score_positive": float(positive["sars2_score"].median()),
        "median_score_negative": float(negative["sars2_score"].median()),
    }, merged


def main(argv=None):
    args = parse_args(argv)
    supplement = Path(args.supplement_dir)
    outdir = Path(args.outdir)

    missing = [
        name for name in ("abd4250_table_s1.xlsx", "abd4250_table_s4.gz", "abd4250_table_s3.xlsx")
        if not (supplement / name).is_file()
    ]
    if missing:
        print(f"missing from {supplement}: {missing}", file=sys.stderr)
        return 1

    peptides, matrix, id_map, truth = build_inputs(supplement, outdir, args.limit_samples)

    configurations = [
        ("zscore", False),
        ("fdr", False),
        ("fdr_and_zscore", False),
        ("zscore", True),
        ("fdr", True),
        ("fdr_and_zscore", True),
    ]

    specific_ids = sars2_specific_peptides(peptides, args.epitope_len)

    results = {}
    for scoring in ("all", "specific"):
        label = (
            "all SARS-CoV-2 peptides"
            if scoring == "all"
            else "SARS-CoV-2-specific peptides only"
        )
        print(f"\n=== scoring on {label}")
        header = ("rule", "concordance", "hits/rep", "cutoff", "sens", "spec", "AUC", "median +/-")
        print("%-16s %-12s %9s %7s %7s %7s %7s %12s" % header)
        for rule, concordance in configurations:
            hits, discordant = hits_for(
                matrix, rule, args.fdr_alpha, args.zscore_threshold, id_map, concordance
            )
            per_sample = hits.sum(axis=0).mean()
            scores = (
                sars2_scores(hits, peptides, id_map, args.epitope_len)
                if scoring == "all"
                else specific_hit_counts(hits, specific_ids, id_map)
            )
            metrics, _ = evaluate(scores, truth, args.score_threshold)
            metrics.update(
                rule=rule,
                concordance=concordance,
                scoring=label,
                mean_hits_per_replicate=round(float(per_sample), 1),
                discordant_peptide_groups=int(discordant),
            )
            key = f"{rule}{'+concordance' if concordance else ''}|{scoring}"
            results[key] = metrics
            print("%-16s %-12s %9.1f %7d %7.3f %7.3f %7.3f %6.0f /%5.0f" % (
                rule, "yes" if concordance else "no", per_sample,
                metrics["best_cutoff"], metrics["sensitivity"], metrics["specificity"],
                metrics["auc"], metrics["median_score_positive"],
                metrics["median_score_negative"],
            ))

    (outdir / "benchmark_results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"\n[benchmark] wrote {outdir / 'benchmark_results.json'}")
    print(
        "\ncutoff is the SARS-CoV-2 score that maximises sensitivity + specificity - 1, "
        "and sens and spec are measured there, so they are the best split this score "
        "can achieve rather than a prospective claim. AUC uses the score itself and so "
        "depends on no cutoff."
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
