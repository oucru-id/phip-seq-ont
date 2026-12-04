process NORMALIZE_SIZE_FACTORS {
    label 'process_medium'

    input:
    path dataset

    output:
    path "sf.phip",      emit: dataset
    path "versions.yml", emit: versions

    script:
    """
    normalize-dataset.py size-factors --input ${dataset} --output sf.phip

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch sf.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
