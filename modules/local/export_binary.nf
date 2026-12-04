process EXPORT_BINARY {
    label 'process_single'

    input:
    path dataset

    output:
    path "${params.dataset_prefix}.phip", emit: dataset
    path "versions.yml",                  emit: versions

    script:
    """
    cp ${dataset} ${params.dataset_prefix}.phip

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch ${params.dataset_prefix}.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
