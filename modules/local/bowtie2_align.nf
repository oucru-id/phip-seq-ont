process BOWTIE2_ALIGN {
    tag "${meta.id}"
    label 'process_medium'
    conda 'bioconda::bowtie2=2.5.5'
    container 'quay.io/biocontainers/bowtie2:2.5.5--h63e9258_2'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.phip_id}.sam"), emit: sam
    path "versions.yml",                          emit: versions

    script:
    // Local alignment: nanopore reads carry indels and the oligo insert is
    // short, so requiring an end-to-end match would discard most reads. The
    // adapter sequence flanking the insert is soft-clipped rather than trimmed.
    """
    ${params.fastq_stream_func} ${reads} | bowtie2 --threads ${task.cpus} ${params.bowtie2_args} -x ${index}/peptide -U - -S ${meta.phip_id}.sam

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2 --version | head -1 | sed 's/^.*version //')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.phip_id}.sam
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: stub
    END_VERSIONS
    """
}
