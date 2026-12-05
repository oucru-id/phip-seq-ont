#!/usr/bin/env python3
"""Validate the sample table and publish the sample id mapping.

phippery identifies samples by integer `sample_id`, while everything a person
reads uses `sample_ID` from the sample table. That mapping used to exist only
implicitly, as the row order of the table, and downstream stages re-derived it
by the order values happened to arrive in a channel. This script writes the
mapping out as a file instead, so it can be checked and joined on.

Sample ids follow the order of rows in the sample table. That is deliberate:
it matches what the previous version did, so existing outputs stay comparable.
"""

import argparse
import sys

import pandas as pd

REQUIRED_COLUMNS = ("fastq_filepath",)
MIN_BEADS_ONLY = 2


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--output", required=True, help="Validated table, indexed by sample_id")
    parser.add_argument("--id-map", required=True, help="CSV mapping sample_id to sample_ID")
    parser.add_argument(
        "--require-beads-only",
        default="true",
        help="Require at least two beads_only samples (needed to fit z-scores)",
    )
    parser.add_argument(
        "--grouping-column",
        default=None,
        help="Sample-table column identifying replicate groups, written to the id map",
    )
    return parser.parse_args(argv)


def as_bool(text):
    return str(text).strip().lower() in ("true", "yes", "on", "1")


def main(argv=None):
    args = parse_args(argv)
    table = pd.read_csv(args.samplesheet, header=0)

    problems = []
    for column in REQUIRED_COLUMNS:
        if column not in table.columns:
            problems.append(f"missing required column '{column}'")

    if "sample_id" in table.columns:
        problems.append(
            "the sample table may not contain a column named 'sample_id': "
            "it is assigned by this pipeline"
        )

    if table.empty:
        problems.append("the sample table has no rows")

    if "sample_ID" in table.columns:
        duplicates = table["sample_ID"][table["sample_ID"].duplicated()].unique()
        if len(duplicates):
            problems.append(f"duplicate sample_ID values: {sorted(duplicates)[:5]}")

    if as_bool(args.require_beads_only):
        if "control_status" not in table.columns:
            problems.append(
                "missing column 'control_status', which is required to fit z-scores "
                "(pass --run_zscore_fit_predict false to skip that stage)"
            )
        else:
            n_beads = int((table["control_status"] == "beads_only").sum())
            if n_beads < MIN_BEADS_ONLY:
                problems.append(
                    f"found {n_beads} sample(s) with control_status 'beads_only', "
                    f"but at least {MIN_BEADS_ONLY} are needed to fit z-scores"
                )
            elif n_beads < 4:
                print(
                    f"[validate-samplesheet] warning: only {n_beads} beads_only samples. "
                    "The z-score model bins peptides by their abundance in the controls, "
                    "so bin quantiles estimated from so few samples are noisy.",
                    file=sys.stderr,
                )

    if problems:
        print("The sample table is not usable:\n", file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        return 1

    table["sample_id"] = range(len(table))
    table = table.set_index("sample_id")
    table.to_csv(args.output, index=True, na_rep="NA")

    label = "sample_ID" if "sample_ID" in table.columns else None
    names = table[label] if label else pd.Series([f"sample_{i}" for i in table.index], index=table.index)
    id_map = pd.DataFrame({"sample_id": table.index, "sample_ID": names.to_numpy()})
    if "control_status" in table.columns:
        id_map["control_status"] = table["control_status"].to_numpy()

    # The replicate group each sample belongs to. Samples sharing a group are
    # replicates of one another, which is what the concordance rule in
    # call-hits.py uses. With no grouping column, every sample is its own
    # group, so the rule becomes a no-op rather than silently merging samples.
    if args.grouping_column:
        if args.grouping_column not in table.columns:
            print(
                f"--grouping-column '{args.grouping_column}' is not a column in "
                f"{args.samplesheet}. Available: {sorted(table.columns)}",
                file=sys.stderr,
            )
            return 1
        raw = table[args.grouping_column]
        missing = raw.isna()
        # A sample with no group value has no replicate partner, so it becomes
        # a group of its own. Grouping all the missing values together would be
        # wrong: beads-only controls typically have no participant at all, and
        # pooling them would treat independent controls as replicates.
        groups = raw.astype(str).where(~missing, names.astype(str))
        if missing.any():
            print(
                f"[validate-samplesheet] {int(missing.sum())} sample(s) have no value in "
                f"'{args.grouping_column}' and are treated as having no replicate: "
                + ", ".join(names[missing].astype(str).tolist()[:8])
            )
        id_map["group"] = groups.to_numpy()
        sizes = groups.value_counts()
        replicated = sizes[sizes > 1]
        print(
            f"[validate-samplesheet] replicate groups from '{args.grouping_column}': "
            f"{len(replicated)} group(s) with replicates, {int((sizes == 1).sum())} single sample(s)"
        )
    else:
        id_map["group"] = names.to_numpy()

    id_map.to_csv(args.id_map, index=False)

    print(f"[validate-samplesheet] {len(table)} samples validated; mapping written to {args.id_map}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
