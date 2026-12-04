process REPLICATE_COUNTS {
    label 'process_medium'

    input:
    path dataset

    output:
    path "replicated_counts.phip", emit: dataset
    path "versions.yml",           emit: versions

    script:
    // Peptides whose oligo inserts are identical cannot be distinguished by
    // alignment, so their counts are pooled here.
    """
    replicate-counts.py -ds ${dataset} -o replicated_counts.phip

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch replicated_counts.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
