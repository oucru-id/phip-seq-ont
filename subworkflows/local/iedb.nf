/*
Annotate enriched peptides against known IEDB epitopes.

  IEDB_INDEX     once: reduce the export to plain linear epitopes, columns
                 located by name rather than by position or by guessing
  IEDB_MATCH     once: which epitopes each library peptide contains, which
                 does not depend on any sample
  IEDB_ANNOTATE  per sample: join that with the sample's hits and z-scores

The previous version did all three for every sample, reading the full export
each time, and paired samples with their hit files by arrival order.
*/

include { IEDB_INDEX    } from '../../modules/local/iedb_index.nf'
include { IEDB_MATCH    } from '../../modules/local/iedb_match.nf'
include { IEDB_ANNOTATE } from '../../modules/local/iedb_annotate.nf'

workflow IEDB {
    take:
        zscore           // the wide z-score matrix, columns named after samples
        hits_per_sample  // [meta, hits file]
        peptide_table

    main:
        IEDB_INDEX(file(params.iedb_tsv, checkIfExists: true))
        IEDB_MATCH(IEDB_INDEX.out.index, peptide_table)

        IEDB_ANNOTATE(
            hits_per_sample,
            zscore.first(),
            IEDB_MATCH.out.summary,
            IEDB_MATCH.out.matches,
            peptide_table
        )

        versions = IEDB_INDEX.out.versions
            .mix(IEDB_MATCH.out.versions, IEDB_ANNOTATE.out.versions)

    emit:
        annotated   = IEDB_ANNOTATE.out.annotated
        significant = IEDB_ANNOTATE.out.significant
        stats       = IEDB_INDEX.out.stats
        versions    = versions
}
