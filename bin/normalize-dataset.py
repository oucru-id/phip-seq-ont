#!/usr/bin/env python3
"""Apply one normalisation layer to the dataset.

These three steps used to be Python snippets embedded in the process
definitions, which meant they could not be read, linted or tested outside a
pipeline run. Behaviour is unchanged; only the location is.

Usage:
    normalize-dataset.py cpm           --input ds.phip --output cpm.phip
    normalize-dataset.py size-factors  --input ds.phip --output sf.phip
    normalize-dataset.py enrichment    --input ds.phip --output fold_enr.phip
"""

import argparse
import sys

from phippery.normalize import counts_per_million, enrichment, size_factors
from phippery.utils import ds_query, dump, load


def add_common(parser):
    parser.add_argument("--input", required=True, help="Input .phip dataset")
    parser.add_argument("--output", required=True, help="Output .phip dataset")
    return parser


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = parser.add_subparsers(dest="layer", required=True)

    add_common(sub.add_parser("cpm", help="Counts per million"))
    add_common(sub.add_parser("size-factors", help="Size-factor normalised counts"))

    enr = add_common(sub.add_parser("enrichment", help="Fold enrichment over the library control"))
    enr.add_argument(
        "--data-table",
        default="cpm",
        help="Layer the enrichment is computed from",
    )

    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    dataset = load(args.input)

    if args.layer == "cpm":
        counts_per_million(dataset)
    elif args.layer == "size-factors":
        size_factors(dataset)
    elif args.layer == "enrichment":
        library = ds_query(dataset, "control_status == 'library'")
        n_library = library.sizes.get("sample_id", 0)
        if n_library == 0:
            # Enrichment is a ratio against the library control. Without any
            # library sample there is nothing to divide by, and the previous
            # version carried on silently, so the published enrichment table
            # could not mean what its name says.
            print(
                "[normalize-dataset] warning: no sample has control_status 'library', "
                "so fold enrichment has no denominator. The table will still be "
                "written, because that is what previous runs did, but it should not "
                "be interpreted. Pass --run_cpm_enr_workflow false to skip this step.",
                file=sys.stderr,
            )
        else:
            print(f"[normalize-dataset] enrichment against {n_library} library sample(s)")
        enrichment(dataset, library, data_table=args.data_table)
    else:
        print(f"unknown layer '{args.layer}'", file=sys.stderr)
        return 1

    dump(dataset, args.output)
    print(f"[normalize-dataset] wrote {args.layer} layer to {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
