#!/usr/bin/env python3
"""Generate the small synthetic ONT dataset used by the test profile and CI.

The repository previously shipped only the upstream Illumina 125 bp example
reads, so nothing committed here exercised the nanopore path, and there was no
ground truth to check an analysis against. This builds both: a peptide subset,
simulated nanopore reads with a known set of enriched peptides, and a matching
IEDB subset.

Deterministic: the same seed always produces byte-identical output, so the
committed files can be regenerated and diffed.

Standard library only, so it runs without the pipeline environment.

Usage:
    python3 tools/dev/make_test_data.py \
        --peptide-table /path/to/peptide_table_with_pdb.csv \
        --iedb-tsv /path/to/epitope_full_v3.tsv
"""

import argparse
import csv
import gzip
import random
import sys
from pathlib import Path

# Columns of the IEDB export, confirmed against epitope_full_v3.tsv:
# 32 columns, a two-row header, the epitope sequence under Epitope/Name and
# the organism under Epitope/Source Organism.
IEDB_COLUMNS = 32
IEDB_EPITOPE_COL = 2
IEDB_ORGANISM_COL = 13

LF = chr(10)  # the csv module writes CRLF by default; keep committed files LF
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# Sample layout: two beads-only controls (the z-score fit needs at least two)
# and two subjects sequenced twice each.
SAMPLES = [
    {"sample_ID": "neg1", "control_status": "beads_only", "subject": None, "replicate": 1},
    {"sample_ID": "neg2", "control_status": "beads_only", "subject": None, "replicate": 2},
    {"sample_ID": "subj1_rep1", "control_status": "empirical", "subject": "subj1", "replicate": 1},
    {"sample_ID": "subj1_rep2", "control_status": "empirical", "subject": "subj1", "replicate": 2},
    {"sample_ID": "subj2_rep1", "control_status": "empirical", "subject": "subj2", "replicate": 1},
    {"sample_ID": "subj2_rep2", "control_status": "empirical", "subject": "subj2", "replicate": 2},
]


def uppercase_insert(oligo):
    """The aligner reference is the uppercase part of the oligo."""
    return "".join(base for base in oligo if base.isupper())


def lowercase_flanks(oligo):
    """The 5' and 3' adapter sequences flanking the insert."""
    insert = uppercase_insert(oligo)
    if not insert:
        return "", ""
    start = oligo.find(insert[0])
    head = oligo[:start]
    tail = oligo[start + len(insert):]
    return head.upper(), tail.upper()


def read_peptide_table(path):
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def choose_subset(rows, n_peptides, rng):
    """Pick a peptide subset that keeps the awkward parts of the real library.

    Deliberately includes duplicate-insert groups and the degenerate short
    insert, because those are the cases that break naive assumptions:
    56% of the real library shares identical inserts, so counting and
    deduplication have to cope with them.
    """
    by_insert = {}
    for row in rows:
        by_insert.setdefault(uppercase_insert(row["oligo"]), []).append(row)

    selected = {}

    def take(row):
        selected[row["id"]] = row

    # Whole duplicate-insert groups, smallest id first for determinism.
    duplicate_groups = sorted(
        (group for group in by_insert.values() if len(group) > 1),
        key=lambda group: (-len(group), int(group[0]["id"])),
    )
    for group in duplicate_groups[:4]:
        for row in group:
            take(row)

    # Any rows carrying a structure, so the dashboard has something to show.
    with_structure = [r for r in rows if (r.get("pdb_id") or "").strip()]
    for row in sorted(with_structure, key=lambda r: int(r["id"]))[:12]:
        take(row)

    # The shortest insert in the library, to exercise a minimum-length filter.
    shortest = min(rows, key=lambda r: (len(uppercase_insert(r["oligo"])), int(r["id"])))
    take(shortest)

    # Fill up, spreading across species so the virus score has structure.
    by_species = {}
    for row in rows:
        by_species.setdefault(row.get("Species", "unknown"), []).append(row)
    species_order = sorted(by_species)
    cursor = {species: 0 for species in species_order}
    while len(selected) < n_peptides:
        added = False
        for species in species_order:
            if len(selected) >= n_peptides:
                break
            candidates = by_species[species]
            while cursor[species] < len(candidates):
                row = candidates[cursor[species]]
                cursor[species] += 1
                if row["id"] not in selected and len(uppercase_insert(row["oligo"])) >= 30:
                    take(row)
                    added = True
                    break
        if not added:
            break

    return [selected[key] for key in sorted(selected, key=int)]


def apply_ont_errors(sequence, rng, p_sub, p_ins, p_del):
    """Apply a simple nanopore-like error model.

    Deletions are made more likely inside homopolymer runs, which is the
    characteristic nanopore error and the reason local alignment is used.
    """
    out = []
    run_base = None
    run_length = 0
    for base in sequence:
        if base == run_base:
            run_length += 1
        else:
            run_base, run_length = base, 1

        del_prob = p_del * (2.5 if run_length >= 3 else 1.0)
        roll = rng.random()
        if roll < del_prob:
            continue
        if roll < del_prob + p_ins:
            out.append(base)
            out.append(base if rng.random() < 0.7 else rng.choice("ACGT"))
            continue
        if roll < del_prob + p_ins + p_sub:
            out.append(rng.choice([b for b in "ACGT" if b != base]))
            continue
        out.append(base)
    return "".join(out)


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def quality_string(length, rng):
    """Phred strings around Q12, typical of older nanopore basecalls."""
    return "".join(chr(33 + max(4, min(30, int(rng.gauss(12, 4))))) for _ in range(length))


def simulate_read(insert, head, tail, rng, args):
    sequence = insert
    # Adapters are usually present; local alignment soft-clips them.
    if rng.random() < 0.7:
        keep = rng.randint(0, len(head))
        sequence = head[len(head) - keep:] + sequence
    if rng.random() < 0.7:
        sequence = sequence + tail[: rng.randint(0, len(tail))]

    sequence = apply_ont_errors(sequence, rng, args.p_sub, args.p_ins, args.p_del)

    # Partial reads: the pore sometimes stops early.
    if rng.random() < 0.15 and len(sequence) > 40:
        cut = rng.randint(int(len(sequence) * 0.1), int(len(sequence) * 0.4))
        sequence = sequence[cut:] if rng.random() < 0.5 else sequence[: len(sequence) - cut]

    if rng.random() < 0.5:
        sequence = reverse_complement(sequence)
    return sequence


def negative_binomial(mean, dispersion, rng):
    """Overdispersed counts via a gamma-Poisson mixture."""
    shape = dispersion
    scale = mean / dispersion if dispersion else mean
    lam = rng.gammavariate(shape, scale) if shape > 0 else mean
    # Knuth's Poisson sampler; the means here are small.
    target = pow(2.718281828459045, -lam)
    product = rng.random()
    count = 0
    while product > target:
        product *= rng.random()
        count += 1
    return count


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--peptide-table", required=True, help="Full peptide table to subset")
    parser.add_argument("--iedb-tsv", help="Real IEDB export, read only for its two-row header")
    parser.add_argument("--outdir", default="tests/data")
    parser.add_argument("--n-peptides", type=int, default=400)
    parser.add_argument("--n-enriched", type=int, default=15)
    parser.add_argument("--baseline-depth", type=float, default=5.0, help="Mean reads per peptide")
    parser.add_argument("--dispersion", type=float, default=3.0)
    parser.add_argument("--p-sub", type=float, default=0.020)
    parser.add_argument("--p-ins", type=float, default=0.015)
    parser.add_argument("--p-del", type=float, default=0.020)
    parser.add_argument("--n-decoy-epitopes", type=int, default=400)
    parser.add_argument("--seed", type=int, default=20261204)
    args = parser.parse_args(argv)

    rng = random.Random(args.seed)
    outdir = Path(args.outdir)
    (outdir / "fastq").mkdir(parents=True, exist_ok=True)

    rows = read_peptide_table(args.peptide_table)
    if "oligo" not in rows[0] or "id" not in rows[0]:
        sys.exit("peptide table must have 'id' and 'oligo' columns")
    subset = choose_subset(rows, args.n_peptides, rng)
    print(f"selected {len(subset)} peptides from {len(rows)}")

    # Peptide table: original ids are kept, deliberately non-contiguous, so
    # that anything assuming "id equals row number" is caught by the tests.
    fieldnames = list(rows[0].keys())
    peptide_path = outdir / "peptide_table_subset.csv"
    with open(peptide_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator=LF)
        writer.writeheader()
        writer.writerows(subset)

    # Enriched peptides, assigned per subject with a small shared overlap so
    # the outputs show both subject-specific and common responses.
    usable = [r for r in subset if len(uppercase_insert(r["oligo"])) >= 60]
    enriched_pool = rng.sample(usable, min(args.n_enriched, len(usable)))
    shared = enriched_pool[:2]
    subj1 = shared + enriched_pool[2 : 2 + (len(enriched_pool) - 2) // 2]
    subj2 = shared + enriched_pool[2 + (len(enriched_pool) - 2) // 2 :]
    enriched_by_subject = {"subj1": subj1, "subj2": subj2}
    factors = {row["id"]: rng.uniform(8.0, 20.0) for row in enriched_pool}

    truth_rows = []
    for sample in SAMPLES:
        subject = sample["subject"]
        enriched_ids = {r["id"] for r in enriched_by_subject.get(subject, [])}
        for row in subset:
            is_enriched = row["id"] in enriched_ids
            truth_rows.append(
                {
                    "sample_ID": sample["sample_ID"],
                    "peptide_id": row["id"],
                    "Species": row.get("Species", ""),
                    "Organism": row.get("Organism", ""),
                    "enrichment_factor": round(factors[row["id"]], 2) if is_enriched else 1.0,
                    "expected_hit": "true" if is_enriched else "false",
                }
            )

    with open(outdir / "truth_enriched.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["sample_ID", "peptide_id", "Species", "Organism", "enrichment_factor", "expected_hit"],
            lineterminator=LF,
        )
        writer.writeheader()
        writer.writerows(truth_rows)

    # Reads
    samplesheet = []
    for sample in SAMPLES:
        name = sample["sample_ID"]
        subject = sample["subject"]
        enriched_ids = {r["id"] for r in enriched_by_subject.get(subject, [])}
        fastq_path = outdir / "fastq" / f"{name}.fastq.gz"
        total = 0
        # mtime=0 keeps the gzip output byte-identical between runs.
        with gzip.GzipFile(fastq_path, "wb", compresslevel=9, mtime=0) as raw:
            for row in subset:
                insert = uppercase_insert(row["oligo"])
                if len(insert) < 20:
                    continue
                head, tail = lowercase_flanks(row["oligo"])
                mean = args.baseline_depth
                if row["id"] in enriched_ids:
                    mean *= factors[row["id"]]
                count = negative_binomial(mean, args.dispersion, rng)
                for index in range(count):
                    sequence = simulate_read(insert, head, tail, rng, args)
                    if len(sequence) < 20:
                        continue
                    total += 1
                    record = (
                        f"@{name}_pep{row['id']}_{index} peptide_id={row['id']}\n"
                        f"{sequence}\n+\n{quality_string(len(sequence), rng)}\n"
                    )
                    raw.write(record.encode("ascii"))
        print(f"{name}: {total} reads -> {fastq_path}")
        samplesheet.append(
            {
                "sample_ID": name,
                "control_status": sample["control_status"],
                "technical_replicate_id": sample["replicate"],
                "subject": subject or "NA",
                "fastq_filepath": f"tests/data/fastq/{name}.fastq.gz",
            }
        )

    with open(outdir / "samplesheet_test.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["sample_ID", "control_status", "technical_replicate_id", "subject", "fastq_filepath"],
            lineterminator=LF,
        )
        writer.writeheader()
        writer.writerows(samplesheet)

    # IEDB subset. The real export has a two-row header and 32 columns; it is
    # reused verbatim when available so the parser is tested against the real
    # shape rather than a guess.
    header_rows = None
    if args.iedb_tsv:
        with open(args.iedb_tsv, newline="", encoding="utf-8", errors="replace") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header_rows = [next(reader), next(reader)]
    if not header_rows:
        first = [""] * IEDB_COLUMNS
        second = [f"col{i}" for i in range(IEDB_COLUMNS)]
        first[IEDB_EPITOPE_COL] = first[IEDB_ORGANISM_COL] = "Epitope"
        second[IEDB_EPITOPE_COL] = "Name"
        second[IEDB_ORGANISM_COL] = "Source Organism"
        header_rows = [first, second]

    width = len(header_rows[1])

    def iedb_row(epitope, organism):
        row = [""] * width
        row[IEDB_EPITOPE_COL] = epitope
        row[IEDB_ORGANISM_COL] = organism
        return row

    iedb_rows = []
    planted = []
    for row in enriched_pool:
        peptide = (row.get("peptide") or "").strip().upper()
        if len(peptide) < 12:
            continue
        start = rng.randint(0, len(peptide) - 10)
        epitope = peptide[start : start + rng.randint(9, 12)]
        organism = row.get("Organism") or row.get("Species") or "Unknown"
        iedb_rows.append(iedb_row(epitope, organism))
        planted.append({"peptide_id": row["id"], "epitope": epitope, "organism": organism})

    # Entries that are not plain sequences, which the real export also
    # contains: these must be filtered out rather than treated as epitopes.
    iedb_rows.append(iedb_row("AA + MCM(A1,A2)", "Synthetic construct"))
    iedb_rows.append(iedb_row("https://www.iedb.org/epitope/0000", "Synthetic construct"))

    for index in range(args.n_decoy_epitopes):
        length = rng.randint(8, 20)
        decoy = "".join(rng.choice(AMINO_ACIDS) for _ in range(length))
        iedb_rows.append(iedb_row(decoy, f"Decoy organism {index % 25}"))

    rng.shuffle(iedb_rows)
    with open(outdir / "iedb_subset.tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter=chr(9), quoting=csv.QUOTE_MINIMAL, lineterminator=LF)
        writer.writerow(header_rows[0])
        writer.writerow(header_rows[1])
        writer.writerows(iedb_rows)

    with open(outdir / "iedb_planted.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["peptide_id", "epitope", "organism"], lineterminator=LF)
        writer.writeheader()
        writer.writerows(planted)

    # A deliberately broken export, used by a unit test to confirm the parser
    # fails loudly instead of silently reporting every peptide as novel.
    with open(outdir / "iedb_malformed.tsv", "w", newline="", encoding="utf-8") as handle:
        handle.write("Epitope\tEpitope\n")
        handle.write("Name\tNot The Organism Column\n")
        handle.write("SIINFEKL\tsomething\n")

    print(
        f"wrote {len(iedb_rows)} IEDB rows ({len(planted)} planted) and "
        f"{len(truth_rows)} truth rows to {outdir}"
    )


if __name__ == "__main__":
    main()
