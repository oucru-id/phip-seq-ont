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
