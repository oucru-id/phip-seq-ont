process DATASET_MERGE {
    label 'process_medium'

    input:
    path datasets

    output:
    path "merged.phip", emit: dataset
    path "versions.yml", emit: versions

    script:
    """
    phippery merge -o merged.phip '*.phip'

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch merged.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
