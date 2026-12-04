#!/usr/bin/env python3
"""Validate the peptide table and settle its index.

The previous version renumbered peptides from row order whenever a
`peptide_id` column was absent, ignoring an existing `id` column. Peptide
identifiers are what the alignment reference, the counts files and every
downstream join are keyed on, so renumbering a subset of a library silently
reassigns counts to the wrong peptides. That went unnoticed because in the
full VIR3 table `id` happens to equal the row number.

An existing identifier is now honoured, and renumbering only happens when the
table carries no identifier at all.
"""

import argparse
import sys

import pandas as pd

ID_CANDIDATES = ("peptide_id", "id")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--peptide-table", required=True)
    parser.add_argument("--output", required=True, help="Validated table, indexed by peptide_id")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    table = pd.read_csv(args.peptide_table, header=0)

    problems = []
    if "oligo" not in table.columns:
        problems.append("missing required column 'oligo'")
    if table.empty:
        problems.append("the peptide table has no rows")

    source = next((name for name in ID_CANDIDATES if name in table.columns), None)

    if source is None:
        print(
            "[validate-peptide-table] warning: no 'peptide_id' or 'id' column found, "
            "so peptides are numbered by row order. If this table is a subset of a "
            "larger library, those numbers will not match the library.",
            file=sys.stderr,
        )
        table["peptide_id"] = range(len(table))
    else:
        if source != "peptide_id":
            table = table.rename(columns={source: "peptide_id"})
        ids = table["peptide_id"]
        if ids.isna().any():
            problems.append(f"column '{source}' has missing values")
        elif not pd.api.types.is_integer_dtype(ids):
            coerced = pd.to_numeric(ids, errors="coerce")
            if coerced.isna().any():
                problems.append(f"column '{source}' must contain integers")
            else:
                table["peptide_id"] = coerced.astype("int64")
        if table["peptide_id"].duplicated().any():
            duplicated = sorted(table["peptide_id"][table["peptide_id"].duplicated()].unique())[:5]
            problems.append(f"column '{source}' has duplicate values, for example {duplicated}")

    if problems:
        print("The peptide table is not usable:\n", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1

    table.set_index("peptide_id", inplace=True)
    table.sort_index(inplace=True)
    table.to_csv(args.output, index=True, na_rep="NA")

    first, last = int(table.index.min()), int(table.index.max())
    contiguous = len(table) == (last - first + 1)
    origin = f"column '{source}'" if source else "row order"
    print(
        f"[validate-peptide-table] {len(table)} peptides, ids {first} to {last} "
        f"from {origin}" + ("" if contiguous else " (not contiguous, which is fine)")
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
