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
        "--min-length",
        type=int,
        default=0,
        help="Skip inserts shorter than this. Real libraries contain degenerate rows: "
             "the VIR3 table has one 3 nt insert, which is not a usable reference.",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    table = pd.read_csv(args.peptide_table, index_col=0, header=0)
    if "oligo" not in table.columns:
        print("the peptide table has no 'oligo' column", file=sys.stderr)
        return 1

    written = 0
    skipped = []
    with open(args.output, "w", encoding="ascii") as handle:
        for peptide_id, row in table.iterrows():
            insert = uppercase_insert(row["oligo"])
            if len(insert) < args.min_length or not insert:
                skipped.append((peptide_id, len(insert)))
                continue
            handle.write(f">{peptide_id}\n{insert}\n")
            written += 1

    print(f"[peptide-fasta] wrote {written} reference sequences to {args.output}")
    if skipped:
        shortest = sorted(skipped, key=lambda item: item[1])[:5]
        print(
            f"[peptide-fasta] skipped {len(skipped)} peptide(s) with an insert shorter "
            f"than {args.min_length} nt, for example "
            + ", ".join(f"id {pid} ({length} nt)" for pid, length in shortest),
            file=sys.stderr,
        )
    if written == 0:
        print("no reference sequences were written", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
