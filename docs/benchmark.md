# Benchmarking against published VirScan data

The example data shipped with this pipeline has about 4,500 reads per sample,
0.30 mapped reads per peptide. That is far too shallow to judge a hit-calling
rule: the z-score rule reports hundreds of hits per sample from single-digit
read counts, and edgeR correctly reports none. See `tests/parity/README.md`.

Shrock et al., Science 2020 (doi:10.1126/science.abd4250, CC BY 4.0) published
VirScan data at real depth with sample labels, so it can settle that question.
The findings below come from inspecting the supplementary files directly.

## What the supplementary tables contain

| Table | Contents | Format |
|---|---|---|
| S1 | Coronavirus library: peptide sequences, protein names, organism | xlsx, 14 columns |
| S3 | Sample metadata and replicate pairs | xlsx, several sheets |
| S4 | **z-scores, IgG, coronavirus library** | csv.gz, 1,101 columns |
| S5 | **z-scores, IgG, virome (VIR3) library** | csv.gz, 1,101 columns |
| S6 | z-scores, IgA, coronavirus library | csv.gz |
| S7, S8 | z-scores, alanine scanning library | csv.gz |
| S11-S18 | Alanine scanning enrichments, HMM epitope mapping | xlsx |
| S19 | Unique epitope clusters, alanine scanning library | xlsx |

Shapes, measured:

- **S5**: 115,753 peptides, 1,098 replicate columns, plus `id`, `group` (the
  z-score bin) and `input`.
- **S3**: 422 samples, `COVID19_status` **232 positive / 190 negative**, with
  `rep_1` and `rep_2` naming the two replicate columns of each sample. All 422
  have both replicates present in S5.
- **S19**: 3,103 antibody footprints as protein plus start and end
  coordinates. **It holds no amino-acid sequences**, so it cannot serve
  directly as a public epitope list for `--public_epitopes_csv`.

## The ids line up with the VIR3 library

Every one of S5's 115,753 ids exists in `VIR3_clean_uppercase.csv` (128,257
peptides, ids 0 to 128,287); 12,504 library peptides are absent from S5,
consistent with filtering before z-scoring. So S5 can be annotated with
Species and Organism from the local library.

**But VIR3 contains no SARS-CoV-2 peptides.** It is the pre-COVID pan-viral
library: 441 species, 1,494 organisms, none matching SARS. Shrock ran VIR3
*alongside* a separate coronavirus library. So S5 cannot be used to ask
whether the pipeline detects SARS-CoV-2; it can be used for everything else in
the virome, and for cross-reactivity.

## The benchmark worth building

For "does this pipeline separate COVID-19 positives from negatives":

- z-scores: **S4** (IgG, coronavirus library)
- annotation: **S1**, which carries peptide sequences and protein names
- labels and replicate pairs: **S3**

That enters the pipeline at the hit-calling stage, so it exercises hit calling,
the replicate concordance rule, virus scoring, IEDB annotation and the FHIR
report, with 232 positive and 190 negative samples as ground truth. It does
not exercise alignment or z-score computation, and the reads are Illumina, not
nanopore, so the alignment path still needs real ONT data.

## Deriving a public epitope list

S19 gives footprint coordinates, not sequences. Turning it into a
`--public_epitopes_csv` means three judgement calls, which is why it is not
automated here:

1. which cluster level counts as one epitope (`Location_cluster` has 207
   clusters, the most widespread appearing in 197 of 338 samples;
   `Combined_cluster` has 643)
2. how many samples make an epitope "public"
3. mapping S19's 10 protein names (`ORF3`, `M`, `ORF6`, ...) onto the library's
   names (`spike`, `membrane`, `envelope`, ...), which share only `ORF3`
   verbatim

With those settled, footprint coordinates can be overlapped with peptide
`Prot_Start` ranges to recover sequences.

## Licence

The article is CC BY 4.0, so the data may be redistributed with attribution.
This repository does not carry a copy: cite the paper wherever these files are
used, and keep them outside version control.

## Result: the benchmark run

`tools/dev/shrock-benchmark.py` builds the inputs from S1, S3 and S4 and then
runs the pipeline's own `bin/call-hits.py` and `bin/virus-score.py` functions
over them, so what is measured is the shipped code. 11,220 peptides, 844
replicate columns, 422 samples (232 positive, 190 negative).

Discrimination is measured on the SARS-CoV-2 virus score. AUC is the honest
summary because it needs no cutoff; the cutoff column is the score maximising
sensitivity + specificity - 1, so sens and spec there are the best split this
score can achieve, not a prospective claim.

### Scoring all SARS-CoV-2 peptides

| rule | concordance | hits/replicate | cutoff | sens | spec | AUC |
|---|---|---|---|---|---|---|
| zscore | no | 198.9 | 131 | 0.035 | 0.968 | **0.419** |
| fdr | no | 286.1 | 141 | 0.259 | 0.784 | 0.504 |
| fdr_and_zscore | no | 198.9 | 131 | 0.035 | 0.968 | 0.419 |
| zscore | yes | 64.7 | 14 | 0.685 | 0.621 | 0.692 |
| fdr | yes | 78.0 | 21 | 0.539 | 0.747 | 0.681 |
| fdr_and_zscore | yes | 64.7 | 14 | 0.685 | 0.621 | 0.692 |

### Scoring SARS-CoV-2-specific peptides only

Of 5,188 SARS-CoV-2 peptides, 4,246 share no 7-mer with any seasonal
coronavirus peptide in the library. Restricting the score to those:

| rule | concordance | hits/replicate | cutoff | sens | spec | AUC |
|---|---|---|---|---|---|---|
| zscore | no | 198.9 | 115 | 0.603 | 0.742 | 0.696 |
| fdr | no | 286.1 | 176 | 0.392 | 0.916 | 0.694 |
| fdr_and_zscore | no | 198.9 | 115 | 0.603 | 0.742 | 0.696 |
| zscore | yes | 64.7 | 25 | 0.642 | 0.868 | **0.789** |
| fdr | yes | 78.0 | 30 | 0.625 | 0.879 | 0.788 |
| fdr_and_zscore | yes | 64.7 | 25 | 0.642 | 0.868 | 0.789 |

## What this settles

**Replicate concordance is the single largest improvement.** AUC goes from
0.419 to 0.692 over all SARS-CoV-2 peptides, and from 0.696 to 0.789 over the
specific ones. On the shallow example data the same rule cut hits by 85% and
looked purely destructive; on data at real depth it is what makes the score
discriminate at all. `--require_replicate_concordance true` is worth using
whenever replicates exist.

**The choice of hit rule barely matters.** `zscore` and `fdr_and_zscore` are
identical to three decimal places in every row, and `fdr` differs by 0.001 to
0.002 in AUC. This follows from something noted earlier: p is computed as
1 - Phi(z), so both criteria threshold the same statistic and the combination
is only the stricter of two cutoffs. The default of `zscore` costs nothing in
discrimination and claims no false discovery rate control.

**Scoring all of a species' peptides is confounded by cross-reactivity.** With
every SARS-CoV-2 peptide counted, the score is *worse than chance* (AUC 0.419)
and pre-pandemic negatives score slightly higher than positives (median 97
against 93). That is this paper's own central finding: antibodies raised
against seasonal coronaviruses react with the SARS-CoV-2 peptides conserved
between them. Excluding peptides that share a 7-mer with any seasonal
coronavirus lifts AUC to 0.696 before concordance and 0.789 after.

An AUC of 0.789 from counting non-overlapping enriched peptides is reasonable
but is not a diagnostic. The paper separated cohorts using specific epitopes
and severity modelling, not a per-species count. The value of this benchmark
is in ranking the pipeline's own options against labelled data, which it does
unambiguously.

## Caveats

- The data enters at hit calling, so alignment, counting and z-score
  computation are not exercised. Those still need real nanopore data.
- The reads are Illumina.
- `tools/dev/prepare-public-epitopes.py` and this script both read files that
  are not in this repository. Download them from the paper and cite it.
