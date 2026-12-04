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
