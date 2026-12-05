#!/usr/bin/env python3
"""Call enriched peptides from the z-score matrix.

This replaces two separate steps that each made their own decision about what
counts as a hit: the FDR step hardcoded an alpha of 0.05, the FHIR report
hardcoded a z-score of 3.5, and the dashboard used a strict greater-than where
everything else used greater-or-equal. Significance is decided once, here, and
every downstream stage reads the result.

The rule is configurable because the two criteria answer different questions:

  fdr              adjusted p-value only. Controls the false discovery rate,
                   but says nothing about effect size.
  zscore           z-score threshold only. Bounds effect size, ignores
                   multiplicity.
  fdr_and_zscore   both. The z-scores come from an empirical binned model
                   rather than an exact normal, so the p-values are
                   approximate; requiring a minimum z as well keeps a peptide
                   from being called on a small shift that happens to clear
                   the multiplicity correction.

Per-sample hit files are written too, one per column, which is what the virus
score and IEDB annotation stages consume.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests

RULES = ("fdr", "zscore", "fdr_and_zscore")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--zscore", required=True, help="Wide z-score CSV, peptides by samples")
    parser.add_argument("--rule", default="fdr_and_zscore", choices=RULES)
    parser.add_argument("--fdr-alpha", type=float, default=0.05)
    parser.add_argument("--zscore-threshold", type=float, default=3.5)
    parser.add_argument(
        "--sample-groups",
        help="sample_id_map.csv, which carries a 'group' column naming each "
             "sample's replicate group",
    )
    parser.add_argument(
        "--require-concordance",
        action="store_true",
        help="Keep a hit only where it is called in every replicate of its group. "
             "This is how upstream phip-flow controls multiplicity, and it makes no "
             "distributional assumption, unlike correcting p-values derived from z.",
    )
    parser.add_argument("--output-dir", default=".", help="Where the matrices are written")
    parser.add_argument(
        "--per-sample-dir",
        default="hits",
        help="Where one hit file per sample is written",
    )
    return parser.parse_args(argv)


def benjamini_hochberg(p_values):
    """BH-adjusted p-values for one sample, ignoring missing entries."""
    adjusted = pd.Series(np.nan, index=p_values.index, dtype=float)
    present = p_values.notna()
    if present.any():
        _, adj, _, _ = multipletests(p_values[present].to_numpy(), method="fdr_bh")
        adjusted.loc[present] = adj
    return adjusted


def read_groups(path, samples):
    """Map replicate group -> the sample columns belonging to it."""
    frame = pd.read_csv(path)
    for column in ("sample_ID", "group"):
        if column not in frame.columns:
            raise ValueError(f"{path}: missing column '{column}'")
    groups = {}
    for row in frame.itertuples():
        name = str(row.sample_ID)
        if name in samples:
            groups.setdefault(str(row.group), []).append(name)
    unknown = set(samples) - {str(r.sample_ID) for r in frame.itertuples()}
    if unknown:
        raise ValueError(
            f"{path}: no replicate group for sample(s) {sorted(unknown)[:8]}"
        )
    return groups


def apply_concordance(hits, groups):
    """Drop hits not seen in every replicate of their group.

    Returns the filtered matrix and the number of peptide-group pairs that were
    called in some replicates but not all. Those are the cases a single-sample
    rule would have kept on the strength of one measurement.
    """
    filtered = hits.copy()
    discordant = 0
    for members in groups.values():
        if len(members) < 2:
            continue
        block = hits[members]
        all_hit = block.all(axis=1)
        any_hit = block.any(axis=1)
        discordant += int((any_hit & ~all_hit).sum())
        for member in members:
            filtered[member] = all_hit
    return filtered, discordant


def main(argv=None):
    args = parse_args(argv)

    if args.require_concordance and not args.sample_groups:
        print("--require-concordance needs --sample-groups", file=sys.stderr)
        return 1

    if not 0.0 < args.fdr_alpha <= 1.0:
        print(f"--fdr-alpha must be in (0, 1], got {args.fdr_alpha}", file=sys.stderr)
        return 1

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    per_sample_dir = Path(args.per_sample_dir)
    per_sample_dir.mkdir(parents=True, exist_ok=True)

    zscores = pd.read_csv(args.zscore, index_col=0, compression="infer")
    if zscores.empty:
        print(f"{args.zscore}: no data", file=sys.stderr)
        return 1

    # One-sided: only enrichment is of interest, never depletion.
    p_values = pd.DataFrame(
        1.0 - norm.cdf(zscores.to_numpy(dtype=float)),
        index=zscores.index,
        columns=zscores.columns,
    )
    adjusted = p_values.apply(benjamini_hochberg)

    by_fdr = adjusted <= args.fdr_alpha
    by_zscore = zscores >= args.zscore_threshold
    if args.rule == "fdr":
        hits = by_fdr
    elif args.rule == "zscore":
        hits = by_zscore
    else:
        hits = by_fdr & by_zscore

    before_concordance = int(hits.to_numpy().sum())
    discordant = 0
    if args.require_concordance:
        groups = read_groups(args.sample_groups, set(hits.columns))
        replicated = {g: m for g, m in groups.items() if len(m) > 1}
        if not replicated:
            print(
                "[call-hits] warning: --require-concordance was asked for, but no "
                "replicate group has more than one sample, so nothing is filtered. "
                "Check --sample_grouping_col.",
                file=sys.stderr,
            )
        hits, discordant = apply_concordance(hits, groups)

    clipped = np.clip(adjusted.astype(float), 1e-300, 1.0)
    log_adjusted = -np.log10(clipped)

    adjusted.to_csv(out_dir / "adjusted_pvalues.csv")
    log_adjusted.to_csv(out_dir / "log_adjusted_pvalues.csv")
    hits.to_csv(out_dir / "significant_hits.csv")
    hits.sum(axis=1).to_csv(out_dir / "oligo_hit_counts.csv", header=["hit_count"])
    hits.sum(axis=0).to_csv(out_dir / "sample_hit_counts.csv", header=["hit_count"])

    # One file per sample, indexed by peptide id, as the virus score and IEDB
    # stages expect. Named after the sample, so nothing downstream has to
    # recover the association from file order.
    for sample in hits.columns:
        frame = hits[[sample]].copy()
        frame.index.name = "id"
        frame.reset_index().to_csv(per_sample_dir / f"{sample}.csv", index=False)

    counts = hits.sum(axis=0)
    print(
        f"[call-hits] rule '{args.rule}', alpha {args.fdr_alpha}, "
        f"z >= {args.zscore_threshold}: "
        + ", ".join(f"{sample} {int(n)}" for sample, n in counts.items())
    )
    if args.rule == "zscore":
        only_fdr = int((by_fdr & ~by_zscore).to_numpy().sum())
        if only_fdr:
            print(
                f"[call-hits] for reference, {only_fdr} peptide-sample pairs would pass "
                f"BH at alpha {args.fdr_alpha} but not z >= {args.zscore_threshold}"
            )
    elif args.rule == "fdr_and_zscore":
        only_fdr = int((by_fdr & ~by_zscore).to_numpy().sum())
        if only_fdr:
            print(
                f"[call-hits] {only_fdr} peptide-sample pairs passed the FDR cutoff but "
                f"not the z-score threshold, and are not counted as hits"
            )
    if args.require_concordance:
        kept = int(hits.to_numpy().sum())
        print(
            f"[call-hits] replicate concordance: {discordant} peptide-group pairs were "
            f"called in some replicates but not all; hits went from {before_concordance} "
            f"to {kept} peptide-sample pairs"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
