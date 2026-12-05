# Parity checks

`compare.py` compares two output directories table by table. It exists so that
a refactoring step can be shown not to change results, and so the places where
results *do* change are stated up front instead of being discovered later.

```bash
python3 tests/parity/compare.py OLD/wide_data NEW/wide_data
python3 tests/parity/compare.py OLD/wide_data NEW/wide_data --tolerance 1e-9 --strict
```

Numeric cells are compared with a tolerance; row and column sets are compared
exactly, so a renamed sample or a dropped peptide is reported as a difference
rather than absorbed as rounding.

## Result for the restructure (commits through the container pinning)

Compared against the pre-refactor outputs, on the same Illumina example
inputs, with a tolerance of 1e-6:

| Table | Result |
|---|---|
| `data_counts`, `data_cpm`, `data_enrichment`, `data_size_factors` | identical |
| `data_zscore`, `significant_hits`, `adjusted_pvalues`, `log_adjusted_pvalues` | identical |
| `oligo_hit_counts`, `sample_hit_counts`, `data_peptide_annotation_table` | identical |
| `data_sample_annotation_table` | differs, expected |
| `data_peptide_annotation_table` | differs, expected |

Counts being identical is the important one: it shows that bowtie2 2.5.5 in a
pinned container reproduces what the host bowtie2 produced, and that filtering
with `-F 0x904` changed nothing, as expected for an aligner that reports one
primary alignment per read.

`data_sample_annotation_table` differs because alignment statistics are now
selected by name rather than by line position: `bases_trimmed` and
`error_rate` are gone, `reads_unmapped`, `average_length` and `maximum_length`
are new, and `reads_mapped` and `raw_total_sequences` are still present, so
`percent_mapped` is unaffected. `fastq_filepath` differs because the inputs
were staged at a different path.

## edgeR tables

`data_edgeR_hits`, `data_edgeR_logfc` and `data_edgeR_logpval` appear only
when `--run_edgeR` is set. The harness reports them as missing if the
reference run had them and the new run did not; that is a configuration
difference, not a regression.

## Result for the module extraction (alignment path)

Re-run after `workflows/alignment.nf` was split into `modules/local` and the
sample identity moved into a meta map. Compared against the containerised run
that preceded it, every analysis table is unchanged:

```
unchanged: adjusted_pvalues, data_counts, data_cpm, data_enrichment,
           data_sample_annotation_table, data_size_factors, data_zscore,
           log_adjusted_pvalues, oligo_hit_counts, sample_hit_counts,
           significant_hits
changed, and expected: data_peptide_annotation_table (duplicate 'id' column
           removed, because the peptide identifier is now the index)
no unexpected differences
```

That covers the parts most likely to break in this kind of move: counts are
produced per sample by a different module, under a different process name,
with the index built once and shared, and they come out identical.

## A note on missing values

An earlier version of `compare.py` reported 9,964 differing cells in
`pdb_id`, which was wrong: the column was identical, but comparing it as
strings made every empty cell differ, because a missing value does not compare
equal to itself. Cells that are missing on both sides now count as equal.
It is worth remembering that a comparison tool can be the thing that is broken.

## Result for normalisation, export and relabelling

The exported tables now carry sample names instead of phippery's integer
positions, so comparing against an earlier run needs the names mapped back:

```bash
python3 tests/parity/compare.py OLD/wide_data NEW/wide_data \
    --map-columns NEW/pipeline_info/sample_id_map.csv
```

With that mapping, every table is unchanged:

```
unchanged: adjusted_pvalues, data_counts, data_cpm, data_enrichment,
           data_peptide_annotation_table, data_sample_annotation_table,
           data_size_factors, data_zscore, log_adjusted_pvalues,
           oligo_hit_counts, sample_hit_counts, significant_hits
no unexpected differences
```

The rename reaches further than the exported matrices, which is the point of
doing it once and early:

| Before | After |
|---|---|
| `wide_data/data_zscore.csv.gz` columns `0,1,2,...` | columns `neg1,neg2,80_1,...` |
| `virusscore/split_hits/hits/0.csv.gz` | `.../neg1.csv.gz` |
| `fhir/0.fhir.json` | `fhir/neg1.fhir.json` |
| `sample_hit_counts` indexed `0,1,2,...` | indexed `neg1,neg2,80_1,...` |

`sample_hit_counts` is indexed by sample rather than by peptide, so the
mapping is applied to its index as well. Its values are identical either way
(18, 24 and 541 hits for the first three samples in both runs).

## Result for unified hit calling and the k-mer virus score

With `--hit_rule fdr`, which reproduces the previous FDR-only behaviour, all
twelve wide tables are unchanged, including `significant_hits` and the
adjusted p-values. The previous step used `padj < 0.05` and the new one uses
the standard Benjamini-Hochberg `padj <= 0.05`; no cell in this data falls
exactly on the boundary.

Virus scores are byte-identical for five of six samples. `neg2` differs
because SARS and batSL each have two hits and share one hit peptide; the old
code ordered tied viruses with an unstable sort, the new code by name. The
same case appears among the 68 historical hit files, where 67 of 68 outputs
are identical.

### The default hit rule changes results, deliberately

The default is now `fdr_and_zscore`. On this data it calls exactly the same
peptides as `z >= 3.5` alone: every peptide with z at least 3.5 also passes
the FDR cut, so the z-score threshold is the binding constraint.

| Sample | FDR only | z >= 3.5 | FDR and z >= 3.5 |
|---|---|---|---|
| neg1 | 18 | 18 | 18 |
| neg2 | 24 | 24 | 24 |
| 80_1 | 541 | 474 | 474 |
| 80_2 | 646 | 625 | 625 |
| 45_1 | 709 | 297 | 297 |
| 45_2 | 661 | 307 | 307 |

The previous pipeline used both columns at once: virus scores came from the
FDR-only hits, while the FHIR report flagged z > 3.5. For 45_1 those two hit
sets differ by more than 400 peptides, so the two reports were describing
different things. Pass `--hit_rule fdr` to reproduce the previous virus
scores exactly.

## Default rule changed to `zscore`, and replicate concordance added

The default `hit_rule` is now `zscore`. On the example data its
`significant_hits` is byte-identical to the previous default,
`fdr_and_zscore`, because every peptide with z at least 3.5 also passes the FDR
cut.

`--require_replicate_concordance true --sample_grouping_col participant_ID`
keeps a hit only where both replicates of a subject call it:

| Sample | zscore | concordant |
|---|---|---|
| neg1 | 18 | 18 |
| neg2 | 24 | 24 |
| 80_1 | 474 | 74 |
| 80_2 | 625 | 74 |
| 45_1 | 297 | 33 |
| 45_2 | 307 | 33 |

### Do not read these numbers as a property of the method

Every sample in the example data has exactly 3,000 reads: 0.30 mapped reads
per peptide across a 10,047-peptide library. Real PhIP-Seq runs at roughly 10
to 100 reads per peptide. At this depth most peptides have zero counts and a
"hit" is often a peptide that caught a few reads by chance, so two replicates
rarely agree, and the 85 percent drop above says more about the subsampled
test files than about concordance.

The same caveat applies to the calibration check that motivated the default:
in the beads-only controls the fraction of z at least 3.5 was 8 to 10 times
what a normal null predicts. That excess is real in principle, since the model
is fitted on two controls, but it is inflated by this extreme shallowness.
Both the hit rule and concordance should be evaluated on real nanopore data
before either default is fixed.

## Result for the IEDB rework, and a correction

Run against the full export (2,249,585 rows, about 800 MB) on the analysis VM:

| Step | Runs | Time | Peak memory |
|---|---|---|---|
| `IEDB_INDEX` | once per run | 33.6 s | 1.1 GB |
| `IEDB_MATCH` | once per library | 10.5 s | 574 MB |
| `IEDB_ANNOTATE` | once per sample | 2.1-2.4 s | 130-170 MB |

The previous version did the equivalent of all three for every sample,
re-reading the export each time, so the heavy work now happens once instead of
once per sample. The index step confirms the column positions the old code
hardcoded: the epitope sequence is column 2 and the source organism column 13,
which is what the old `organism_col_idx = 13` assumed. It was right for this
export, and nothing in the old code would have noticed if it stopped being.

Of the export, 179,211 rows (8%) are dropped as not being plain sequences:
entries such as `AA + MCM(A1,A2)` describe modified residues and cannot occur
as a substring of a library peptide.

### Raising the minimum epitope length does not fix the novelty rate

The plan assumed an `epitope_length_min` of 4 saturated the match rate and
that 8 would fix it. Measured on the full export against the whole VIR3
library, that is wrong:

| `epitope_length_min` | Unique epitopes | Peptides containing one | Novel |
|---|---|---|---|
| 4 | 2,067,458 | 10,031 of 10,047 (99.8%) | 16 |
| 8 | 2,046,663 | 10,028 of 10,047 (99.8%) | 19 |

Lowering the floor to 4 adds only about 21,000 epitopes, because IEDB holds
very few entries that short. The saturation comes from the two million
8-to-35-residue epitopes already there: across a 39-residue peptide they cover
essentially any sequence. So `is_novel` is close to meaningless for this
library at any minimum length, and "99.8% match rate" is not evidence of
anything biological.

The default stays at 8 because a 4-residue match is not evidence of shared
epitope anyway, but the novelty column should not be read as a finding. What
is likely to be informative, and is already emitted per peptide, is
`longest_match_length` and `num_distinct_epitopes`. Two further options worth
testing on real data: require the matched epitope's source organism to agree
with the peptide's organism, and match against a curated subset such as the
neutralising-epitope list rather than the whole export. Note also that
`Known epitopes inside hits` counts every overlapping substring match, so 474
hit peptides yielding 22,747 matches is roughly 48 overlapping epitopes per
peptide, not 48 distinct findings.

## edgeR runs again, and says there is nothing to find

edgeR had not run successfully in this repository for some time. It now
completes in 14 s on the example data and its layers reach the exported
tables. It calls **zero hits in every sample**, where the z-score rule calls
297 to 625.

That is not a failure of the step. Checked directly:

- the model fitted: logFC spans -11.07 to +6.91, and p-values are present for
  all 10,047 peptides in each of the four empirical samples (the beads-only
  columns are not tested, which accounts for the missing values)
- the smallest raw p-value anywhere is **0.0144**
- Benjamini-Hochberg over 10,047 tests needs the smallest p below
  **4.98e-6** before it can call even one hit

So edgeR is three orders of magnitude from significance, and reports that
honestly.

### Why, and what it says about the z-scores

The example data is far too shallow for an inferential claim:

| | |
|---|---|
| total reads per sample | 4,324 to 5,172 |
| peptides with zero counts | 7,449 to 8,676 of 10,047 |
| highest count anywhere | 595 |

The five strongest z-scores in sample 45_1 are backed by 6 to 8 reads against
zero in both controls. For example peptide 1445 scores z = 15.2 from 8 reads.
A peptide with 8 of a sample's ~4,500 reads is not distinguishable from noise
once 10,047 tests are accounted for, which is exactly what edgeR reports.

This is the mechanism behind the calibration excess recorded earlier. Where
three quarters of control counts are zero, the bin-level standard deviation
the z-score divides by is tiny, so any non-zero count becomes many standard
deviations from the mean. The z-scores are not measuring enrichment at this
depth; they are measuring the smallness of the control variance.

**Neither caller should be judged from this data.** The comparison needs real
nanopore depth (`Percobaan1_VIR3` in the bucket) before any default hit rule
is settled.
