#!/usr/bin/env python3
"""Compare two sets of pipeline outputs, table by table.

Used to show that a refactoring step did not change results, and to make the
places where results *do* change explicit rather than discovered later.

Numeric columns are compared with a tolerance, because the exported tables are
floating point. Row and column sets are compared exactly: a renamed sample or
a dropped peptide is a difference, not a rounding error.

Usage:
    python3 tests/parity/compare.py OLD_DIR NEW_DIR
    python3 tests/parity/compare.py OLD_DIR NEW_DIR --tolerance 1e-6 --only data_counts
"""

import argparse
import sys
from pathlib import Path

import pandas as pd

# Tables where a difference means the analysis changed.
ANALYSIS_TABLES = {
    "data_counts",
    "data_cpm",
    "data_enrichment",
    "data_size_factors",
    "data_zscore",
    "significant_hits",
    "adjusted_pvalues",
    "log_adjusted_pvalues",
    "oligo_hit_counts",
    "sample_hit_counts",
}

# Tables that are expected to differ after the refactor, with the reason.
EXPECTED_DIFFERENCES = {
    "data_sample_annotation_table": (
        "alignment statistics are now selected by name instead of by line "
        "position, and samtools is pinned to a different version"
    ),
    "data_peptide_annotation_table": (
        "the duplicate 'id' column is gone: the peptide identifier is now the "
        "index, instead of the index being row order and 'id' being carried "
        "alongside it"
    ),
}


def load(path):
    return pd.read_csv(path, index_col=0, compression="infer", low_memory=False)


def table_name(path):
    name = path.name
    for suffix in (".csv.gz", ".csv"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def compare_frames(old, new, tolerance):
    """Return a list of human-readable differences between two tables."""
    problems = []

    if list(old.columns) != list(new.columns):
        missing = [c for c in old.columns if c not in new.columns]
        added = [c for c in new.columns if c not in old.columns]
        if missing:
            problems.append(f"columns missing: {missing[:8]}")
        if added:
            problems.append(f"columns added: {added[:8]}")
        if not missing and not added:
            problems.append("column order changed")

    if len(old.index) != len(new.index):
        problems.append(f"row count {len(old.index)} -> {len(new.index)}")
    else:
        old_index = set(old.index.astype(str))
        new_index = set(new.index.astype(str))
        if old_index != new_index:
            problems.append(
                f"row labels differ, for example {sorted(old_index - new_index)[:5]}"
            )

    shared_columns = [c for c in old.columns if c in new.columns]
    shared_index = old.index.intersection(new.index)
    if not shared_columns or len(shared_index) == 0:
        return problems

    old_shared = old.loc[shared_index, shared_columns]
    new_shared = new.loc[shared_index, shared_columns]

    for column in shared_columns:
        left, right = old_shared[column], new_shared[column]
        both_bool = pd.api.types.is_bool_dtype(left) and pd.api.types.is_bool_dtype(right)
        if both_bool:
            # Hit matrices are boolean; subtraction is not defined for them, and
            # a tolerance would be meaningless anyway.
            mismatches = int((left != right).sum())
            if mismatches:
                problems.append(f"{column}: {mismatches} cells differ")
        elif pd.api.types.is_numeric_dtype(left) and pd.api.types.is_numeric_dtype(right):
            both_nan = left.isna() & right.isna()
            delta = (left - right).abs()
            delta[both_nan] = 0.0
            nan_mismatch = (left.isna() != right.isna()).sum()
            worst = delta.max(skipna=True)
            exceeded = int((delta > tolerance).sum())
            if nan_mismatch:
                problems.append(f"{column}: {nan_mismatch} cells differ in missingness")
            if exceeded:
                problems.append(
                    f"{column}: {exceeded} cells differ by more than {tolerance:g} "
                    f"(largest {worst:g})"
                )
        else:
            # Missing on both sides counts as equal. Without this, columns of
            # pandas' string dtype report every empty cell as a difference,
            # because NA does not compare equal to itself.
            both_missing = left.isna() & right.isna()
            differing = ~both_missing & (left.astype(str) != right.astype(str))
            mismatches = int(differing.sum())
            if mismatches:
                problems.append(f"{column}: {mismatches} cells differ")

    return problems


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("old_dir", help="Reference output directory (for example results/wide_data)")
    parser.add_argument("new_dir", help="New output directory")
    parser.add_argument("--tolerance", type=float, default=1e-6)
    parser.add_argument("--only", action="append", help="Compare only this table (repeatable)")
    parser.add_argument(
        "--map-columns",
        metavar="SAMPLE_ID_MAP",
        help="sample_id_map.csv. Renames sample_ID columns in the new tables back to "
             "the integer ids used by the old ones, so a run that renamed its columns "
             "can still be compared cell for cell against one that did not.",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Treat expected differences as failures too",
    )
    args = parser.parse_args(argv)

    old_dir, new_dir = Path(args.old_dir), Path(args.new_dir)

    column_map = {}
    if args.map_columns:
        mapping = pd.read_csv(args.map_columns)
        for column in ("sample_id", "sample_ID"):
            if column not in mapping.columns:
                print(f"{args.map_columns}: missing column '{column}'", file=sys.stderr)
                return 1
        column_map = {str(row.sample_ID): str(row.sample_id) for row in mapping.itertuples()}
        print(f"mapping {len(column_map)} sample columns back to integer ids\n")
    old_tables = {table_name(p): p for p in sorted(old_dir.glob("*.csv*"))}
    new_tables = {table_name(p): p for p in sorted(new_dir.glob("*.csv*"))}

    names = sorted(set(old_tables) | set(new_tables))
    if args.only:
        names = [n for n in names if n in set(args.only)]

    identical, changed, expected, skipped = [], [], [], []

    for name in names:
        if name not in old_tables:
            skipped.append(f"{name}: only in {new_dir}")
            continue
        if name not in new_tables:
            changed.append((name, [f"missing from {new_dir}"]))
            continue

        try:
            old, new = load(old_tables[name]), load(new_tables[name])
        except (ValueError, OSError) as error:
            changed.append((name, [f"could not be read: {error}"]))
            continue

        if column_map:
            new = new.rename(columns=column_map)
            # Some tables are indexed by sample rather than by peptide, so the
            # renamed labels appear in the index instead of the columns.
            index_labels = [str(label) for label in new.index]
            if index_labels and all(label in column_map for label in index_labels):
                new.index = [column_map[label] for label in index_labels]

        problems = compare_frames(old, new, args.tolerance)
        if not problems:
            identical.append(name)
        elif name in EXPECTED_DIFFERENCES and not args.strict:
            expected.append((name, problems))
        else:
            changed.append((name, problems))

    print(f"comparing {old_dir} -> {new_dir} (tolerance {args.tolerance:g})\n")

    if identical:
        print("unchanged:")
        for name in identical:
            print(f"  {name}")

    if expected:
        print("\nchanged, and expected to change:")
        for name, problems in expected:
            print(f"  {name}: {EXPECTED_DIFFERENCES[name]}")
            for problem in problems[:4]:
                print(f"      {problem}")

    if skipped:
        print("\nnot compared:")
        for note in skipped:
            print(f"  {note}")

    if changed:
        print("\nCHANGED UNEXPECTEDLY:")
        for name, problems in changed:
            print(f"  {name}")
            for problem in problems[:6]:
                print(f"      {problem}")
        analysis_changed = [n for n, _ in changed if n in ANALYSIS_TABLES]
        if analysis_changed:
            print(f"\nanalysis tables affected: {', '.join(analysis_changed)}")
        return 1

    print("\nno unexpected differences")
    return 0


if __name__ == "__main__":
    sys.exit(main())
