process SAMTOOLS_STATS {
    tag "${meta.id}"
    label 'process_low'
    conda 'bioconda::samtools=1.22.1'
    container 'quay.io/biocontainers/samtools:1.22.1--h96c455f_0'

    input:
    tuple val(meta), path(sam)

    output:
    tuple val(meta), path("${meta.phip_id}.stats"), emit: stats
    path "versions.yml",                            emit: versions

    script:
    // Lines are selected by name. A positional selection over the SN block
    // silently picks different metrics when samtools changes their order, and
    // the dataset builder turns whatever it finds into column names, so
    // percent_mapped would quietly lose its inputs.
    """
    samtools stats ${sam} | grep ^SN | cut -f 2- | grep -E '^(raw total sequences|reads mapped|reads unmapped|average length|maximum length):' > ${meta.phip_id}.stats

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    """
    printf 'raw total sequences:\t0\nreads mapped:\t0\n' > ${meta.phip_id}.stats
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: stub
    END_VERSIONS
    """
}
