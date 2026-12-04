/*
Align each sample against the peptide reference and count reads per peptide.

The index is passed as a value channel, so every sample reuses the one index
without the cross-join on a dummy key that the previous version needed.
*/

include { BOWTIE2_ALIGN     } from '../../modules/local/bowtie2_align.nf'
include { SAMTOOLS_IDXSTATS } from '../../modules/local/samtools_idxstats.nf'
include { SAMTOOLS_STATS    } from '../../modules/local/samtools_stats.nf'

workflow ALIGN_COUNT {
    take:
        reads   // [meta, fastq]
        index   // the bowtie2 index directory, reused by every sample

    main:
        BOWTIE2_ALIGN(reads, index)
        SAMTOOLS_IDXSTATS(BOWTIE2_ALIGN.out.sam)
        SAMTOOLS_STATS(BOWTIE2_ALIGN.out.sam)

        versions = BOWTIE2_ALIGN.out.versions
            .mix(SAMTOOLS_IDXSTATS.out.versions, SAMTOOLS_STATS.out.versions)

    emit:
        sam      = BOWTIE2_ALIGN.out.sam
        counts   = SAMTOOLS_IDXSTATS.out.counts
        stats    = SAMTOOLS_STATS.out.stats
        versions = versions
}
