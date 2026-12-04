process BOWTIE2_BUILD {
    label 'process_medium'
    conda 'bioconda::bowtie2=2.5.5'
    container 'quay.io/biocontainers/bowtie2:2.5.5--h63e9258_2'

    input:
    path fasta

    output:
    path "peptide_index",  emit: index
    path "versions.yml",   emit: versions

    script:
    """
    mkdir -p peptide_index
    bowtie2-build --threads ${task.cpus} ${fasta} peptide_index/peptide

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: \$(bowtie2-build --version | head -1 | sed 's/^.*version //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p peptide_index
    touch peptide_index/peptide.1.bt2
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bowtie2: stub
    END_VERSIONS
    """
}
