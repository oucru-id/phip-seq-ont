#!/usr/bin/env python3
"""Combine one sample's hits with the library-wide IEDB matches.

Writes the same four files as before, per sample:

  <sample>_annotated_peptides.csv    every peptide, with its z-score, whether
                                     it is a hit, and its IEDB matches
  <sample>_significant_epitopes.csv  the known epitopes inside hit peptides
  <sample>_novel_peptides.csv        peptides containing no known epitope
  <sample>_annotation_summary.txt    counts

Two columns are replaced by one. The previous version carried
`is_significant`, from its own z-score cutoff, and `has_virus_hit`, from the
hit files, so a single file could disagree with itself about what a hit was.
`is_hit` is read from the hit calling stage, so it matches the virus scores
and the FHIR report.

A sample that is missing from the z-score matrix is an error. The previous
version created an empty z-score column for it and carried on.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--sample", required=True)
    parser.add_argument("--hits", required=True, help="Per-sample hits: id, <sample>")
    parser.add_argument("--zscore", required=True, help="Wide z-score matrix, columns are samples")
    parser.add_argument("--summary", required=True, help="Per-peptide output of iedb-match.py")
    parser.add_argument("--matches", required=True, help="Per-match output of iedb-match.py")
    parser.add_argument("--peptide-table", required=True)
    parser.add_argument("--organism-column", default="Organism")
    parser.add_argument("--output-dir", default=".")
    return parser.parse_args(argv)


def as_bool(series):
    if series.dtype == bool:
        return series
    return series.astype(str).str.strip().str.lower().isin({"true", "1", "yes"})


def main(argv=None):
    args = parse_args(argv)
    sample = args.sample
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    zscores = pd.read_csv(args.zscore, index_col=0, compression="infer")
    if sample not in zscores.columns:
        print(
            f"sample '{sample}' is not a column of {args.zscore}; columns are "
            f"{list(zscores.columns)[:10]}",
            file=sys.stderr,
        )
        return 1

    hits = pd.read_csv(args.hits, compression="infer")
    if list(hits.columns) != ["id", sample]:
        print(
            f"{args.hits}: expected columns ['id', '{sample}'], found {list(hits.columns)}",
            file=sys.stderr,
        )
        return 1

    summary = pd.read_csv(args.summary, sep="\t", compression="infer")
    matches = pd.read_csv(args.matches, sep="\t", compression="infer")

    peptides = pd.read_csv(args.peptide_table, low_memory=False)
    id_column = next((c for c in ("peptide_id", "id") if c in peptides.columns), None)
    if id_column is None:
        print(f"{args.peptide_table}: needs a 'peptide_id' or 'id' column", file=sys.stderr)
        return 1
    organism = (
        peptides.set_index(id_column)[args.organism_column]
        if args.organism_column in peptides.columns
        else pd.Series(dtype=str)
    )

    annotated = summary.copy()
    annotated.insert(0, "sample_id", sample)
    annotated["organism"] = annotated["peptide_id"].map(organism)
    annotated["zscore"] = annotated["peptide_id"].map(zscores[sample])
    is_hit = pd.Series(as_bool(hits[sample]).to_numpy(), index=hits["id"])
    annotated["is_hit"] = annotated["peptide_id"].map(is_hit).fillna(False).astype(bool)

    unmatched = set(hits["id"]) - set(annotated["peptide_id"])
    if unmatched:
        print(
            f"[iedb-annotate] warning: {len(unmatched)} peptide id(s) in the hit file are not "
            f"in the IEDB match summary, so they are not annotated",
            file=sys.stderr,
        )

    annotated = annotated[
        [
            "sample_id", "peptide_id", "peptide_sequence", "organism", "zscore", "is_hit",
            "num_epitope_matches", "num_distinct_epitopes", "longest_match_length", "is_novel",
        ]
    ]

    hit_ids = set(annotated.loc[annotated["is_hit"], "peptide_id"])
    significant = matches[matches["peptide_id"].isin(hit_ids)].copy()
    significant.insert(0, "sample_id", sample)
    significant["peptide_zscore"] = significant["peptide_id"].map(zscores[sample])

    novel = annotated[annotated["is_novel"]].copy()

    annotated.to_csv(out / f"{sample}_annotated_peptides.csv", index=False)
    significant.to_csv(out / f"{sample}_significant_epitopes.csv", index=False)
    novel.to_csv(out / f"{sample}_novel_peptides.csv", index=False)

    n = len(annotated)
    n_hits = int(annotated["is_hit"].sum())
    n_novel = int(annotated["is_novel"].sum())
    novel_hits = int((annotated["is_novel"] & annotated["is_hit"]).sum())
    matched_hits = n_hits - novel_hits
    lines = [
        f"IEDB epitope annotation, sample {sample}",
        "",
        f"Peptides:                          {n}",
        f"  containing a known epitope:      {n - n_novel} ({100 * (n - n_novel) / n:.1f}%)",
        f"  containing none (novel):         {n_novel} ({100 * n_novel / n:.1f}%)",
        "",
        f"Hit peptides:                      {n_hits}",
        f"  containing a known epitope:      {matched_hits}",
        f"  containing none (novel hits):    {novel_hits}",
        f"Known epitopes inside hits:        {len(significant)}",
        "",
        "A hit is whatever the hit calling stage called, so these counts agree with",
        "the virus scores and the FHIR report for the same run.",
    ]
    (out / f"{sample}_annotation_summary.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")

    print(
        f"[iedb-annotate] {sample}: {n_hits} hits, {matched_hits} contain a known epitope, "
        f"{novel_hits} novel"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
