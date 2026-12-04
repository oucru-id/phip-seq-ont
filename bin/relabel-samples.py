#!/usr/bin/env python3
"""Rename the integer sample columns of the exported tables to sample_ID.

phippery identifies samples by an integer position, so the exported matrices
come out with columns 0, 1, 2 and so on. Everything downstream then had to
work out which column was which sample, and did so by position: the
visualisation stage zipped sample names onto columns in order, and the IEDB
stage paired per-sample files with sample names in the order they arrived in a
channel. Those are the same assumption written twice, and neither was checked.

Renaming once, here, removes the guesswork: every consumer afterwards sees the
names from the sample table. A table whose columns only partly match the
mapping is an error, not something to paper over.
"""

import argparse
import shutil
import sys
from pathlib import Path

import pandas as pd


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--id-map", required=True, help="CSV with sample_id and sample_ID columns")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("tables", nargs="+", help="Exported CSV files to relabel")
    return parser.parse_args(argv)


def load_mapping(path):
    frame = pd.read_csv(path)
    for column in ("sample_id", "sample_ID"):
        if column not in frame.columns:
            raise ValueError(f"{path}: missing column '{column}'")
    mapping = {str(row.sample_id): str(row.sample_ID) for row in frame.itertuples()}
    if len(set(mapping.values())) != len(mapping):
        raise ValueError(f"{path}: sample_ID values are not unique")
    return mapping


def main(argv=None):
    args = parse_args(argv)
    mapping = load_mapping(args.id_map)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    renamed, copied = [], []
    for name in args.tables:
        path = Path(name)
        destination = out_dir / path.name
        frame = pd.read_csv(path, index_col=0, compression="infer", low_memory=False)
        columns = [str(c) for c in frame.columns]

        matching = [c for c in columns if c in mapping]
        if not matching:
            # Not a per-sample matrix: the peptide annotation table, for
            # example. Pass it through untouched.
            shutil.copyfile(path, destination)
            copied.append(path.name)
            continue

        if len(matching) != len(columns):
            unmatched = [c for c in columns if c not in mapping]
            print(
                f"{path.name}: {len(matching)} of {len(columns)} columns match the "
                f"sample mapping, which means the mapping and this table disagree. "
                f"Unmatched: {unmatched[:8]}",
                file=sys.stderr,
            )
            return 1

        frame.columns = [mapping[c] for c in columns]
        frame.to_csv(destination, compression="infer")
        renamed.append(path.name)

    print(
        f"[relabel-samples] renamed sample columns in {len(renamed)} table(s), "
        f"passed through {len(copied)}"
    )
    for name in sorted(renamed):
        print(f"  renamed: {name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
