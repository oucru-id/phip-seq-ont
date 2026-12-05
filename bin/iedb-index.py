#!/usr/bin/env python3
"""Reduce the IEDB epitope export to the linear epitopes this pipeline can match.

The export is large (about 800 MB for the full set) and has a two-row header:
the first row names a block ("Epitope", "Related Object", ...) and the second
names the field within it. The previous implementation read the whole file
again for every sample, guessed which column held epitope sequences by
inspecting the first few thousand rows for peptide-like strings, read the
two-row header as data, and took the organism from a hardcoded column
position. A change in the export's column order would silently have paired
epitopes with the wrong organism.

Here the two columns are found by name, the file is read once and streamed,
and anything unexpected is an error rather than an empty result.

Only exact, linear sequences of the 20 standard amino acids are kept. Entries
such as "AA + MCM(A1,A2)" describe modified residues and cannot appear as a
substring of a library peptide, so dropping them loses nothing.
"""

import argparse
import csv
import gzip
import json
import re
import sys
from collections import defaultdict

import pandas as pd

EPITOPE_COLUMN = ("Epitope", "Name")
ORGANISM_COLUMN = ("Epitope", "Source Organism")
STANDARD_AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]+")


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, encoding="utf-8", errors="replace", newline="")


def locate_columns(path):
    """Return the positions of the epitope and organism columns, by name."""
    with open_text(path) as handle:
        reader = csv.reader(handle, delimiter="\t")
        try:
            blocks, fields = next(reader), next(reader)
        except StopIteration:
            raise ValueError(f"{path}: fewer than two header rows")

    if len(blocks) != len(fields):
        raise ValueError(
            f"{path}: the two header rows have different lengths "
            f"({len(blocks)} and {len(fields)}); is this an IEDB export?"
        )

    names = [(b.strip(), f.strip()) for b, f in zip(blocks, fields)]
    positions = {}
    for wanted in (EPITOPE_COLUMN, ORGANISM_COLUMN):
        matches = [i for i, name in enumerate(names) if name == wanted]
        if not matches:
            available = sorted({f"{b} / {f}" for b, f in names if b == wanted[0]})
            raise ValueError(
                f"{path}: no column '{wanted[0]} / {wanted[1]}'. "
                f"Columns under '{wanted[0]}': {available}"
            )
        positions[wanted] = matches[0]
    return positions[EPITOPE_COLUMN], positions[ORGANISM_COLUMN], len(names)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--iedb-tsv", required=True, help="IEDB epitope export, optionally gzipped")
    parser.add_argument("--min-length", type=int, default=8)
    parser.add_argument("--max-length", type=int, default=35)
    parser.add_argument("--output", required=True, help="Epitope index, TSV (gzipped if it ends in .gz)")
    parser.add_argument("--stats", required=True, help="JSON summary of what was kept and why")
    parser.add_argument("--chunk-size", type=int, default=250_000)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    if not 1 <= args.min_length <= args.max_length:
        print(
            f"need 1 <= --min-length <= --max-length, got {args.min_length} and {args.max_length}",
            file=sys.stderr,
        )
        return 1

    try:
        name_col, organism_col, n_columns = locate_columns(args.iedb_tsv)
    except ValueError as error:
        print(error, file=sys.stderr)
        return 1

    print(
        f"[iedb-index] epitope sequence in column {name_col}, source organism in "
        f"column {organism_col}, of {n_columns}"
    )

    organisms = defaultdict(set)
    records = defaultdict(int)
    stats = {
        "rows": 0,
        "rows_without_name": 0,
        "dropped_not_a_plain_sequence": 0,
        "dropped_outside_length_range": 0,
        "rows_kept": 0,
    }

    reader = pd.read_csv(
        args.iedb_tsv,
        sep="\t",
        header=None,
        skiprows=2,
        usecols=[name_col, organism_col],
        dtype=str,
        chunksize=args.chunk_size,
        compression="infer",
        keep_default_na=False,
    )
    for chunk in reader:
        stats["rows"] += len(chunk)
        names = chunk[name_col].str.strip().str.upper()
        source = chunk[organism_col].str.strip()

        has_name = names != ""
        stats["rows_without_name"] += int((~has_name).sum())

        plain = has_name & names.str.fullmatch(STANDARD_AA.pattern)
        stats["dropped_not_a_plain_sequence"] += int((has_name & ~plain).sum())

        lengths = names.str.len()
        in_range = plain & lengths.between(args.min_length, args.max_length)
        stats["dropped_outside_length_range"] += int((plain & ~in_range).sum())

        kept = in_range
        stats["rows_kept"] += int(kept.sum())
        for epitope, organism in zip(names[kept], source[kept]):
            records[epitope] += 1
            organisms[epitope].add(organism or "Unknown")

    stats["unique_epitopes"] = len(records)
    stats["min_length"] = args.min_length
    stats["max_length"] = args.max_length
    stats["epitope_column"] = name_col
    stats["organism_column"] = organism_col

    if not records:
        print(
            "no epitopes survived filtering; check the length range and that this is "
            "an IEDB epitope export",
            file=sys.stderr,
        )
        return 1

    index = pd.DataFrame(
        {
            "epitope": list(records),
            "length": [len(e) for e in records],
            "n_records": [records[e] for e in records],
            "source_organisms": ["; ".join(sorted(organisms[e])) for e in records],
        }
    ).sort_values("epitope")
    index.to_csv(args.output, sep="\t", index=False, compression="infer")

    with open(args.stats, "w", encoding="utf-8") as handle:
        json.dump(stats, handle, indent=2)

    print(
        f"[iedb-index] {stats['rows']} rows -> {stats['unique_epitopes']} unique epitopes of "
        f"{args.min_length}-{args.max_length} residues "
        f"({stats['dropped_not_a_plain_sequence']} not plain sequences, "
        f"{stats['dropped_outside_length_range']} outside the length range)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
