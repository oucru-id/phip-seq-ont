#!/usr/bin/env python3
"""Merge per-sample virus score files into one species-by-sample table.

Each input is named <sample>.scores.csv, so the sample comes from the file
name. The previous version parsed that name as an integer and looked the
sample up by row position in the sample table; once samples were named, every
file failed to parse, a bare except skipped each one, and the step exited
having merged nothing.

Columns follow the order of the sample id map, so the table reads in the same
order as every other output. A score file for a sample that is not in the map,
or a sample in the map with no score file, is an error.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

SUFFIX = ".scores.csv"


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--id-map", required=True, help="sample_id_map.csv")
    parser.add_argument("--level", default="Species", help="Column naming the virus grouping")
    parser.add_argument("--output", required=True)
    parser.add_argument("scores", nargs="+", help="<sample>.scores.csv files")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    order = pd.read_csv(args.id_map)["sample_ID"].astype(str).tolist()

    columns = {}
    for name in args.scores:
        path = Path(name)
        if not path.name.endswith(SUFFIX):
            print(f"{path.name}: expected a name ending in {SUFFIX}", file=sys.stderr)
            return 1
        sample = path.name[: -len(SUFFIX)]
        frame = pd.read_csv(path)
        if args.level not in frame.columns:
            print(
                f"{path.name}: no '{args.level}' column; found {list(frame.columns)}",
                file=sys.stderr,
            )
            return 1
        values = [c for c in frame.columns if c != args.level]
        if len(values) != 1:
            print(f"{path.name}: expected one score column, found {values}", file=sys.stderr)
            return 1
        columns[sample] = frame.set_index(args.level)[values[0]]

    unknown = sorted(set(columns) - set(order))
    missing = [s for s in order if s not in columns]
    if unknown:
        print(f"score files for samples not in the id map: {unknown}", file=sys.stderr)
        return 1
    if missing:
        print(f"no score file for samples: {missing}", file=sys.stderr)
        return 1

    merged = pd.DataFrame(columns).reindex(columns=order).fillna(0).astype(int)
    merged.index.name = args.level
    merged.to_csv(args.output)
    print(
        f"[merge-virus-scores] {merged.shape[0]} {args.level.lower()} groups x "
        f"{merged.shape[1]} samples -> {args.output}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
