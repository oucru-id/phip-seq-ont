#!/usr/bin/env python3
"""Score each virus by its number of non-overlapping enriched peptides.

VirScan-style scoring: a virus is credited with each enriched peptide that
does not share an epitope with a peptide already credited, so a run of
overlapping tiles counts as one response rather than several.

"Shares an epitope" means the two peptides have a common amino-acid run of at
least `epitope_len` residues. The previous implementation tested that with
difflib's longest-match against every already-credited peptide, which is
quadratic in the number of hits. Two strings share a common substring of
length at least k if and only if they share a substring of length exactly k,
so the same test is a set intersection over k-mers, which is linear. The
result is identical; tests/test_virus_score.py checks the equivalence.

Assignment is greedy and global: viruses are visited from most hits to fewest,
and a peptide credited to one virus blocks overlapping peptides from every
virus visited afterwards. Ties are now broken by name. The previous version
broke them with an unstable sort, so the order among viruses with equal hit
counts was not defined.
"""

import argparse
import sys

import pandas as pd

LIBRARY_COLUMNS = ["id", "Species", "Organism", "Entry", "peptide"]


def kmers(sequence, k):
    if not isinstance(sequence, str) or len(sequence) < k:
        return frozenset()
    return frozenset(sequence[i : i + k] for i in range(len(sequence) - k + 1))


def calc_virus_scores(hits, level, epitope_len, details=None):
    """Score viruses from a boolean Series indexed by LIBRARY_COLUMNS.

    Returns a Series of scores indexed by `level`, covering every value of
    `level` present in the input, with zero for viruses that have no hits.
    """
    hits = hits.astype(bool)
    nhits = hits.groupby(level=level).sum()
    scores = pd.Series(0, index=nhits.index, name=hits.name, dtype=int)

    positive = nhits[nhits > 0]
    # Most hits first; ties broken by name so the outcome is defined.
    order = sorted(positive.index, key=lambda virus: (-int(positive[virus]), str(virus)))

    hit_rows = hits[hits]
    by_virus = hit_rows.groupby(level=level)
    assigned = set()

    for virus in order:
        group = by_virus.get_group(virus)
        score = 0
        for peptide_id, peptide in zip(
            group.index.get_level_values("id"),
            group.index.get_level_values("peptide"),
        ):
            mers = kmers(peptide, epitope_len)
            novel = assigned.isdisjoint(mers)
            if novel:
                score += 1
                assigned.update(mers)
            if details is not None:
                details.append(
                    {
                        "peptide_id": peptide_id,
                        level: virus,
                        "counted": novel,
                    }
                )
        scores[virus] = score
    return scores


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--hits", required=True, help="Per-sample hits CSV: id, <sample>")
    parser.add_argument("--peptide-table", required=True)
    parser.add_argument("--level", default="Species", help="Peptide-table column to group by")
    parser.add_argument("--epitope-len", type=int, default=7)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--details",
        help="Optional CSV recording, for each hit peptide, which virus it was "
             "attributed to and whether it counted towards the score",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)

    if args.epitope_len < 1:
        print(f"--epitope-len must be at least 1, got {args.epitope_len}", file=sys.stderr)
        return 1

    hits = pd.read_csv(args.hits, index_col=0, compression="infer").squeeze("columns")
    if not isinstance(hits, pd.Series):
        print(f"{args.hits}: expected exactly one sample column", file=sys.stderr)
        return 1

    library = pd.read_csv(args.peptide_table, low_memory=False)
    if "id" not in library.columns and "peptide_id" in library.columns:
        library = library.rename(columns={"peptide_id": "id"})
    missing = [c for c in LIBRARY_COLUMNS if c not in library.columns]
    if missing:
        print(f"{args.peptide_table}: missing columns {missing}", file=sys.stderr)
        return 1
    if args.level not in LIBRARY_COLUMNS:
        print(f"--level must be one of {LIBRARY_COLUMNS}, got '{args.level}'", file=sys.stderr)
        return 1

    merged = pd.merge(library[LIBRARY_COLUMNS], hits.reset_index(), on="id").set_index(LIBRARY_COLUMNS)
    unmatched = len(hits) - len(merged)
    if unmatched:
        print(
            f"[virus-score] warning: {unmatched} hit row(s) have no matching peptide id "
            f"in the peptide table and were ignored",
            file=sys.stderr,
        )

    details = [] if args.details else None
    scores = calc_virus_scores(merged[hits.name], args.level, args.epitope_len, details)
    scores.to_csv(args.output, header=True)

    if details is not None:
        pd.DataFrame(details).to_csv(args.details, index=False)

    total = int(merged[hits.name].astype(bool).sum())
    print(
        f"[virus-score] {hits.name}: {total} hit peptides, "
        f"{int(scores.sum())} counted across {int((scores > 0).sum())} {args.level.lower()} groups"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
