process NORMALIZE_CPM {
    label 'process_medium'

    input:
    path dataset

    output:
    path "cpm.phip",     emit: dataset
    path "versions.yml", emit: versions

    script:
    """
    normalize-dataset.py cpm --input ${dataset} --output cpm.phip

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch cpm.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
