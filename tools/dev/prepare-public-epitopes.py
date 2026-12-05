#!/usr/bin/env python3
"""Turn a published epitope table into the CSV the aggregation stage wants.

The pipeline expects a CSV with one column of amino-acid sequences, named by
--public_epitopes_col. This converts a spreadsheet or CSV into that shape and
reports what it did, so the result can be checked.

Written for Table S19 of Shrock et al., Science 2020
(doi:10.1126/science.abd4250), which reports the 823 epitopes mapped in that
study. That file cannot be fetched automatically: the publisher's site refuses
automated requests, so somebody has to download it:

    https://www.science.org/doi/10.1126/science.abd4250
    -> Supplementary Materials -> abd4250_table_s19.xlsx

The article is published under CC BY 4.0, so the data may be redistributed
with attribution. Even so, this repository does not carry a copy: the file is
not ours to version, and the conversion is one command. Cite the paper
wherever the output is used.

The column holding the sequences is not assumed. Pass --column if you know it;
otherwise every column is inspected and the one that looks most like
amino-acid sequences is reported, for you to confirm.

Usage:
    python3 tools/dev/prepare-public-epitopes.py \
        --input abd4250_table_s19.xlsx \
        --output public_epitopes.csv
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
PLAIN_SEQUENCE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", required=True, help="Downloaded .xlsx, .xls or .csv")
    parser.add_argument("--sheet", default=0, help="Worksheet name or index, for spreadsheets")
    parser.add_argument("--column", default=None, help="Column holding the amino-acid sequences")
    parser.add_argument(
        "--output-column",
        default="peptide_translate",
        help="Name of the single column written out; must match --public_epitopes_col",
    )
    parser.add_argument("--min-length", type=int, default=7, help="Ignore sequences shorter than this")
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def read_table(path, sheet):
    suffix = Path(path).suffix.lower()
    if suffix in (".xlsx", ".xls"):
        try:
            return pd.read_excel(path, sheet_name=sheet)
        except ImportError:
            print(
                "reading .xlsx needs openpyxl; either `pip install openpyxl` or save the "
                "sheet as CSV and pass that instead",
                file=sys.stderr,
            )
            raise SystemExit(1)
    return pd.read_csv(path)


def sequence_score(series):
    """How much of this column looks like a plain amino-acid sequence."""
    values = series.dropna().astype(str).str.strip().str.upper()
    if values.empty:
        return 0.0, 0
    plain = values.str.fullmatch(PLAIN_SEQUENCE.pattern)
    usable = values[plain.fillna(False)]
    long_enough = usable[usable.str.len() >= 7]
    return len(long_enough) / len(values), len(long_enough)


def main(argv=None):
    args = parse_args(argv)
    table = read_table(args.input, args.sheet)
    print(f"[prepare-public-epitopes] {args.input}: {len(table)} rows, columns: {list(table.columns)}")

    scored = sorted(
        ((sequence_score(table[c]), c) for c in table.columns), key=lambda item: item[0], reverse=True
    )
    print("[prepare-public-epitopes] how sequence-like each column is:")
    for (fraction, count), name in scored[:6]:
        print(f"    {name!r}: {fraction:.0%} plain amino-acid sequences ({count} usable)")

    if args.column:
        if args.column not in table.columns:
            print(f"--column '{args.column}' is not in the table", file=sys.stderr)
            return 1
        column = args.column
    else:
        (fraction, count), column = scored[0]
        if fraction < 0.5 or count == 0:
            print(
                "no column looks like amino-acid sequences; pass --column explicitly "
                "after looking at the table",
                file=sys.stderr,
            )
            return 1
        print(f"[prepare-public-epitopes] using column {column!r}; pass --column to override")

    sequences = (
        table[column].dropna().astype(str).str.strip().str.upper()
        .str.split("*").str[0]
    )
    plain = sequences[sequences.str.fullmatch(PLAIN_SEQUENCE.pattern).fillna(False)]
    kept = plain[plain.str.len() >= args.min_length].drop_duplicates().sort_values()

    dropped = len(sequences) - len(plain)
    if dropped:
        print(
            f"[prepare-public-epitopes] dropped {dropped} value(s) that are not plain "
            f"amino-acid sequences"
        )

    if kept.empty:
        print("no usable sequences were found", file=sys.stderr)
        return 1

    pd.DataFrame({args.output_column: kept}).to_csv(args.output, index=False)
    print(
        f"[prepare-public-epitopes] wrote {len(kept)} unique sequences "
        f"({kept.str.len().min()}-{kept.str.len().max()} residues) to {args.output}"
    )
    print(
        "[prepare-public-epitopes] use it with:\n"
        f"    --summarize_by_organism true --public_epitopes_csv {args.output} "
        f"--public_epitopes_col {args.output_column}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
