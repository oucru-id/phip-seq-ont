process SAMTOOLS_IDXSTATS {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::samtools=1.22.1'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0'

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.phip_id}.counts"), emit: counts
    path "versions.yml",                             emit: versions

    script:
    // Reads are filtered on SAM flags, never on MAPQ: about half of this
    // library consists of peptides whose inserts are identical, so a read from
    // one of them has no unique best alignment and therefore a low MAPQ by
    // definition. Duplicate inserts are pooled later by REPLICATE_COUNTS.
    // 0x904 = unmapped + secondary + supplementary.
    """
    samtools view -u -F ${params.sam_flag_filter} -@ ${task.cpus} ${sam} | samtools sort -@ ${task.cpus} -o ${meta.phip_id}.bam -
    samtools index -b ${meta.phip_id}.bam
    samtools idxstats ${meta.phip_id}.bam | cut -f 1,3 | sed '/^*/d' > ${meta.phip_id}.counts

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    printf '0\t0\n' > ${meta.phip_id}.counts
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
