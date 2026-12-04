#!/usr/bin/env python3
"""Write the alignment reference from the peptide table.

Each record is the uppercase part of the `oligo` column, which is the peptide
insert without its flanking adapter sequence, named by `peptide_id`. Those
names are what the counts files are keyed on, so they must match the peptide
table exactly.

Replaces generate-fasta.py, which opened a second file it never used and so
left a stray `<something>.fasta` behind in every task directory.
"""

import argparse
import sys

import pandas as pd


def uppercase_insert(oligo):
    return "".join(base for base in str(oligo) if base.isupper())


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--peptide-table", required=True, help="Validated table, indexed by peptide_id")
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--reference-table",
        required=True,
        help="Peptide table restricted to the peptides actually written to the FASTA. "
             "The dataset builder requires the counts index and the peptide table to "
             "match exactly, so a filtered reference needs a filtered table with it.",
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=0,
        help="Skip inserts shorter than this. Real libraries contain degenerate rows: "
             "the VIR3 table has one 3 nt insert, which is not a usable reference. "
             "Default 0 keeps every peptide.",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    table = pd.read_csv(args.peptide_table, index_col=0, header=0)
    if "oligo" not in table.columns:
        print("the peptide table has no 'oligo' column", file=sys.stderr)
        return 1

    kept = []
    skipped = []
    with open(args.output, "w", encoding="ascii") as handle:
        for peptide_id, row in table.iterrows():
            insert = uppercase_insert(row["oligo"])
            if not insert or len(insert) < args.min_length:
                skipped.append((peptide_id, len(insert)))
                continue
            handle.write(f">{peptide_id}\n{insert}\n")
            kept.append(peptide_id)

    # The counts produced from this reference have one row per sequence, and
    # the dataset builder asserts that index matches the peptide table, so the
    # table written here is the one the rest of the pipeline must use.
    table.loc[kept].to_csv(args.reference_table, index=True, na_rep="NA")

    print(f"[peptide-fasta] wrote {len(kept)} reference sequences to {args.output}")
    if skipped:
        shortest = sorted(skipped, key=lambda item: item[1])[:5]
        print(
            f"[peptide-fasta] left out {len(skipped)} peptide(s) with an insert shorter "
            f"than {args.min_length} nt, for example "
            + ", ".join(f"id {pid} ({length} nt)" for pid, length in shortest)
            + ". They are absent from the reference table as well, so counts and "
            "peptide annotations stay aligned.",
            file=sys.stderr,
        )
    if not kept:
        print("no reference sequences were written", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
