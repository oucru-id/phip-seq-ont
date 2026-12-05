#!/usr/bin/env python3
"""Concatenate the per-sample organism summaries into two tables.

Ported from a Nextflow script template. It now takes the input directory as an
argument instead of assuming a directory literally named "input", and it says
plainly when it finds nothing rather than writing an empty file.
"""

import argparse
import os
import sys

import pandas as pd

PEPTIDE_DTYPES = {
    "peptide": str,
    "n_replicates": int,
    "EBS": float,
    "hit": str,
    "sample": str,
    "public": bool,
}

ORGANISM_DTYPES = {
    "sample": str,
    "organism": str,
    "n_hits_all": int,
    "n_discordant_all": int,
    "max_ebs_all": float,
    "mean_ebs_all": float,
    "n_hits_public": int,
    "n_discordant_public": int,
    "max_ebs_public": float,
    "mean_ebs_public": float,
}

OUTPUTS = [
    ("peptide.ebs.csv.gz", PEPTIDE_DTYPES),
    ("organism.summary.csv.gz", ORGANISM_DTYPES),
]


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--input-dir", default="input")
    parser.add_argument("--output-dir", default=".")
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if not os.path.isdir(args.input_dir):
        print(f"{args.input_dir} is not a directory", file=sys.stderr)
        return 1

    names = sorted(os.listdir(args.input_dir))
    written = 0
    for suffix, dtypes in OUTPUTS:
        parts = [name for name in names if name.endswith(suffix)]
        if not parts:
            print(f"no per-sample files ending in {suffix} in {args.input_dir}", file=sys.stderr)
            return 1
        frame = pd.concat(
            [pd.read_csv(os.path.join(args.input_dir, name), dtype=dtypes) for name in parts]
        )
        destination = os.path.join(args.output_dir, suffix)
        frame.to_csv(destination, index=False)
        print(f"[join-organisms] {len(parts)} sample(s), {len(frame)} rows -> {destination}")
        written += 1
    return 0 if written else 1


if __name__ == "__main__":
    sys.exit(main())
