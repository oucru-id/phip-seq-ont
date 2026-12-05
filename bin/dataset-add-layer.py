#!/usr/bin/env python3
"""Add result tables from edgeR or BEER back into the dataset as layers.

Each CSV becomes a layer named after the file, so edgeR_hits.csv becomes the
`edgeR_hits` layer. The values are added as a bare array, which means the rows
and columns must already be in the dataset's order. That is why the edgeR step
exports its own tables from this same dataset instead of reading the published
ones, whose columns have been renamed to sample names.

This checks the shape before adding, rather than trusting it: a silently
transposed or reordered layer would attach every peptide's result to the wrong
peptide.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
from phippery.utils import add_enrichment_layer_from_array, dump, load


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--dataset", required=True, help="Input .phip dataset")
    parser.add_argument("--output", required=True, help="Output .phip dataset")
    parser.add_argument("tables", nargs="+", help="CSV files to add as layers")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    dataset = load(args.dataset)
    expected = (dataset.sizes["peptide_id"], dataset.sizes["sample_id"])

    added = []
    for name in sorted(args.tables):
        path = Path(name)
        if path.suffix != ".csv":
            continue
        frame = pd.read_csv(path, index_col=0)
        if frame.shape != expected:
            print(
                f"{path.name}: shape {frame.shape} does not match the dataset "
                f"{expected} (peptides, samples), so its values cannot be aligned",
                file=sys.stderr,
            )
            return 1
        layer = path.name.split(".")[0]
        add_enrichment_layer_from_array(dataset, frame.values, new_table_name=layer)
        added.append(layer)

    if not added:
        print("no CSV tables were given", file=sys.stderr)
        return 1

    dump(dataset, args.output)
    print(f"[dataset-add-layer] added {', '.join(added)} to {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
