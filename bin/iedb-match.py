#!/usr/bin/env python3
"""Find which known IEDB epitopes each library peptide contains.

A peptide contains an epitope when the epitope's sequence appears in it
exactly. Every substring of the peptide whose length lies in the configured
range is looked up in the epitope index, which is the same test the previous
implementation used.

What changed is when it runs. Which epitopes a peptide contains depends only
on the peptide and the index, not on any sample, so this runs once per
library. The previous version repeated the match, and re-read the IEDB
export, for every sample.
"""

import argparse
import sys

import pandas as pd


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--index", required=True, help="Output of iedb-index.py")
    parser.add_argument("--peptide-table", required=True)
    parser.add_argument("--sequence-column", default="peptide")
    parser.add_argument("--min-length", type=int, default=8)
    parser.add_argument("--max-length", type=int, default=35)
    parser.add_argument("--matches", required=True, help="One row per epitope found in a peptide")
    parser.add_argument("--summary", required=True, help="One row per peptide")
    return parser.parse_args(argv)


def find_matches(sequence, epitopes, lengths):
    """Every (epitope, start) where an indexed epitope occurs in the sequence."""
    found = []
    n = len(sequence)
    for length in lengths:
        if length > n:
            break
        for start in range(n - length + 1):
            candidate = sequence[start : start + length]
            if candidate in epitopes:
                found.append((candidate, start, start + length))
    return found


def main(argv=None):
    args = parse_args(argv)

    index = pd.read_csv(args.index, sep="\t", dtype={"epitope": str}, compression="infer")
    for column in ("epitope", "source_organisms"):
        if column not in index.columns:
            print(f"{args.index}: missing column '{column}'", file=sys.stderr)
            return 1
    organisms = dict(zip(index["epitope"], index["source_organisms"]))
    lengths = sorted(
        {len(e) for e in organisms} & set(range(args.min_length, args.max_length + 1))
    )

    peptides = pd.read_csv(args.peptide_table, low_memory=False)
    id_column = next((c for c in ("peptide_id", "id") if c in peptides.columns), None)
    if id_column is None:
        print(f"{args.peptide_table}: needs a 'peptide_id' or 'id' column", file=sys.stderr)
        return 1
    if args.sequence_column not in peptides.columns:
        print(
            f"{args.peptide_table}: no column '{args.sequence_column}'. "
            f"Set --peptide_seq_col to the column holding amino-acid sequences.",
            file=sys.stderr,
        )
        return 1

    match_rows = []
    summary_rows = []
    for peptide_id, raw in zip(peptides[id_column], peptides[args.sequence_column]):
        sequence = str(raw).strip().upper() if pd.notna(raw) else ""
        hits = find_matches(sequence, organisms, lengths)
        for epitope, start, end in hits:
            match_rows.append(
                {
                    "peptide_id": peptide_id,
                    "epitope_sequence": epitope,
                    "start_position": start,
                    "end_position": end,
                    "epitope_length": end - start,
                    "epitope_source_organisms": organisms[epitope],
                }
            )
        summary_rows.append(
            {
                "peptide_id": peptide_id,
                "peptide_sequence": sequence,
                "num_epitope_matches": len(hits),
                "num_distinct_epitopes": len({e for e, _, _ in hits}),
                "longest_match_length": max((end - start for _, start, end in hits), default=0),
                "is_novel": not hits,
            }
        )

    matches = pd.DataFrame(
        match_rows,
        columns=[
            "peptide_id", "epitope_sequence", "start_position", "end_position",
            "epitope_length", "epitope_source_organisms",
        ],
    )
    summary = pd.DataFrame(summary_rows)
    matches.to_csv(args.matches, sep="\t", index=False, compression="infer")
    summary.to_csv(args.summary, sep="\t", index=False, compression="infer")

    n = len(summary)
    matched = int((~summary["is_novel"]).sum())
    print(
        f"[iedb-match] {n} peptides against {len(organisms)} epitopes "
        f"({args.min_length}-{args.max_length} residues): {matched} contain at least one "
        f"known epitope ({100 * matched / n:.1f}%), {n - matched} contain none"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
