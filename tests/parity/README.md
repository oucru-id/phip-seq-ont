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
