#!/usr/bin/env python3
"""Map enriched peptides onto protein structures for the dashboard.

For each PDB entry referenced by the peptide table, this records every hit
peptide that belongs to it, as a residue range taken from the peptide's start
position in the protein. The dashboard reads the resulting epitope_data.csv
and highlights those ranges on the structure.

Two changes from the version that was embedded in the workflow:

Hits come from the hit calling stage rather than from a separate comparison
against the z-score threshold. The old code used a strict `zscore > threshold`
here while the rest of the pipeline used `>=`, so a peptide sitting exactly on
the threshold appeared in the virus score but not on the structure.

The per-structure HTML it wrote was described as "interactive" but contained
no viewer: it was a static list of residue ranges with a note saying to use
the Streamlit app instead. It now writes a plain summary and says so.
"""

import argparse
import json
import shutil
import sys
from pathlib import Path

import pandas as pd

STRUCTURE_SUFFIXES = (".pdb", ".PDB", ".cif", ".CIF", ".ent", ".mmcif")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--hits", required=True, help="Wide hits matrix, peptides by samples")
    parser.add_argument("--zscore", required=True, help="Wide z-score matrix, for the reported values")
    parser.add_argument("--peptide-table", required=True)
    parser.add_argument("--pdb-dir", required=True)
    parser.add_argument("--structure-dir", default="pdb_files", help="Where structures are copied")
    parser.add_argument("--output", default="epitope_data.csv")
    parser.add_argument("--summary-dir", default=".", help="Where the per-structure summaries go")
    return parser.parse_args(argv)


def as_bool(frame):
    if frame.to_numpy().dtype == bool:
        return frame
    return frame.astype(str).apply(lambda col: col.str.strip().str.lower().isin({"true", "1", "yes"}))


def main(argv=None):
    args = parse_args(argv)
    structures = Path(args.structure_dir)
    structures.mkdir(parents=True, exist_ok=True)
    summaries = Path(args.summary_dir)
    summaries.mkdir(parents=True, exist_ok=True)

    columns = ["pdb_id", "peptide_id", "sample", "start", "end", "length", "zscore", "sequence"]

    peptides = pd.read_csv(args.peptide_table, low_memory=False)
    id_column = next((c for c in ("peptide_id", "id") if c in peptides.columns), None)
    if id_column is None:
        print(f"{args.peptide_table}: needs a 'peptide_id' or 'id' column", file=sys.stderr)
        return 1
    peptides = peptides.rename(columns={id_column: "peptide_id"})

    if "pdb_id" not in peptides.columns:
        print(
            f"{args.peptide_table} has no 'pdb_id' column, so no peptide can be placed "
            f"on a structure",
            file=sys.stderr,
        )
        pd.DataFrame(columns=columns).to_csv(args.output, index=False)
        return 0

    with_structure = peptides.dropna(subset=["pdb_id"])
    with_structure = with_structure[with_structure["pdb_id"].astype(str).str.strip() != ""]
    if with_structure.empty:
        print(
            "no peptide in the table names a PDB structure; writing an empty epitope table"
        )
        pd.DataFrame(columns=columns).to_csv(args.output, index=False)
        return 0

    hits = as_bool(pd.read_csv(args.hits, index_col=0, compression="infer"))
    zscores = pd.read_csv(args.zscore, index_col=0, compression="infer")
    missing = set(hits.columns) - set(zscores.columns)
    if missing:
        print(f"samples in the hits matrix but not the z-scores: {sorted(missing)}", file=sys.stderr)
        return 1

    # Copy the structures actually referenced, so the dashboard works offline.
    source_dir = Path(args.pdb_dir)
    copied, absent = [], []
    for pdb_id in sorted(with_structure["pdb_id"].astype(str).str.strip().unique()):
        for suffix in STRUCTURE_SUFFIXES:
            candidate = source_dir / f"{pdb_id}{suffix}"
            if candidate.exists():
                shutil.copy2(candidate, structures / f"{pdb_id}{suffix.lower()}")
                copied.append(pdb_id)
                break
        else:
            absent.append(pdb_id)
    if absent:
        print(
            f"[structure-epitopes] {len(absent)} structure(s) named in the peptide table are "
            f"not in {source_dir}: {absent[:8]}. The dashboard will try to download them "
            f"unless PHIPSEQ_OFFLINE is set.",
            file=sys.stderr,
        )

    rows = []
    for pdb_id, group in with_structure.groupby(with_structure["pdb_id"].astype(str).str.strip()):
        ids = [i for i in group["peptide_id"] if i in hits.index]
        if not ids:
            continue
        for sample in hits.columns:
            called = hits.loc[ids, sample]
            for peptide_id in [i for i in ids if bool(called.get(i, False))]:
                row = group[group["peptide_id"] == peptide_id].iloc[0]
                sequence = str(row.get("peptide") or row.get("Sequence") or "")
                length = len(sequence) if sequence and sequence != "nan" else 35
                try:
                    start = int(float(row["Prot_Start"]))
                except (KeyError, TypeError, ValueError):
                    print(
                        f"[structure-epitopes] peptide {peptide_id} has no usable Prot_Start, "
                        f"so it cannot be placed on {pdb_id}",
                        file=sys.stderr,
                    )
                    continue
                rows.append(
                    {
                        "pdb_id": pdb_id,
                        "peptide_id": peptide_id,
                        "sample": sample,
                        "start": start,
                        "end": start + length - 1,
                        "length": length,
                        "zscore": round(float(zscores.loc[peptide_id, sample]), 2),
                        "sequence": sequence if sequence != "nan" else "Unknown",
                    }
                )

    table = pd.DataFrame(rows, columns=columns)
    table.to_csv(args.output, index=False)

    for pdb_id in sorted(set(table["pdb_id"])) if not table.empty else []:
        block = table[table["pdb_id"] == pdb_id]
        ranges = sorted({(int(r.start), int(r.end)) for r in block.itertuples()})
        payload = {
            "pdb_id": pdb_id,
            "samples": sorted(block["sample"].unique().tolist()),
            "n_hit_peptides": int(block["peptide_id"].nunique()),
            "residue_ranges": [{"start": s, "end": e} for s, e in ranges],
        }
        (summaries / f"{pdb_id}_epitopes.json").write_text(
            json.dumps(payload, indent=2), encoding="utf-8"
        )

    print(
        f"[structure-epitopes] {len(table)} peptide-sample placements across "
        f"{table['pdb_id'].nunique() if not table.empty else 0} structure(s); "
        f"copied {len(copied)} structure file(s)"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
