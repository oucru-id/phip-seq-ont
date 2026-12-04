#!/usr/bin/env python3
"""Fit the beads-only model and compute per-peptide z-scores.

phippery bins peptides by their abundance in the beads-only controls and
compares each sample against the bin it falls in. The bin size and the
quantile limits were hardcoded, which made the single most consequential
setting in the analysis invisible from the command line: with fewer peptides
than one bin requires, every peptide ends up in one bin, and with few control
samples the quantiles are estimated from very little data.

They are parameters now, and the script reports what it actually did.
"""

import argparse
import sys

from phippery.modeling import zscore
from phippery.utils import ds_query, dump, load


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input", required=True, help="Input .phip dataset")
    parser.add_argument("--output", required=True, help="Output .phip dataset")
    parser.add_argument("--data-table", default="cpm", help="Layer the z-scores are computed from")
    parser.add_argument("--min-peptides-per-bin", type=int, default=300)
    parser.add_argument("--lower-quantile", type=float, default=0.05)
    parser.add_argument("--upper-quantile", type=float, default=0.95)
    parser.add_argument("--new-table-name", default="zscore")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    if not 0.0 <= args.lower_quantile < args.upper_quantile <= 1.0:
        print(
            f"quantile limits must satisfy 0 <= lower < upper <= 1, got "
            f"{args.lower_quantile} and {args.upper_quantile}",
            file=sys.stderr,
        )
        return 1

    dataset = load(args.input)
    beads = ds_query(dataset, "control_status == 'beads_only'")

    n_beads = beads.sizes.get("sample_id", 0)
    n_peptides = dataset.sizes.get("peptide_id", 0)
    if n_beads == 0:
        print(
            "no sample has control_status 'beads_only', so there is no model to fit",
            file=sys.stderr,
        )
        return 1

    print(
        f"[zscore-fit-predict] fitting on {n_beads} beads-only sample(s) over "
        f"{n_peptides} peptides, bins of at least {args.min_peptides_per_bin} peptides, "
        f"quantiles {args.lower_quantile} to {args.upper_quantile}"
    )
    if n_peptides < args.min_peptides_per_bin:
        print(
            f"[zscore-fit-predict] note: {n_peptides} peptides is fewer than one bin "
            f"({args.min_peptides_per_bin}), so every peptide shares a single bin.",
            file=sys.stderr,
        )
    if n_beads < 4:
        print(
            f"[zscore-fit-predict] warning: bin quantiles are estimated from only "
            f"{n_beads} control sample(s), which makes them noisy.",
            file=sys.stderr,
        )

    zscore_ds = zscore(
        dataset,
        beads,
        data_table=args.data_table,
        min_Npeptides_per_bin=args.min_peptides_per_bin,
        lower_quantile_limit=args.lower_quantile,
        upper_quantile_limit=args.upper_quantile,
        inplace=False,
        new_table_name=args.new_table_name,
    )

    dump(zscore_ds, args.output)
    print(f"[zscore-fit-predict] wrote {args.new_table_name} layer to {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
