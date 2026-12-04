/*
Validate the peptide table and build the alignment reference from it.

The reference sequences are named by peptide_id, and the counts files are
keyed on those names, so the identifiers in the peptide table are what ties
counts back to peptides.
*/

include { VALIDATE_PEPTIDE_TABLE } from '../../modules/local/validate_peptide_table.nf'
include { PEPTIDE_FASTA          } from '../../modules/local/peptide_fasta.nf'
include { BOWTIE2_BUILD          } from '../../modules/local/bowtie2_build.nf'

workflow PREPARE_REFERENCE {
    take:
        peptide_table

    main:
        VALIDATE_PEPTIDE_TABLE(peptide_table)
        PEPTIDE_FASTA(VALIDATE_PEPTIDE_TABLE.out.csv)
        BOWTIE2_BUILD(PEPTIDE_FASTA.out.fasta)

        versions = VALIDATE_PEPTIDE_TABLE.out.versions
            .mix(PEPTIDE_FASTA.out.versions, BOWTIE2_BUILD.out.versions)

    emit:
        peptide_table = PEPTIDE_FASTA.out.peptide_table
        fasta         = PEPTIDE_FASTA.out.fasta
        index         = BOWTIE2_BUILD.out.index
        versions      = versions
}
