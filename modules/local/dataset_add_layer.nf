process DATASET_ADD_LAYER {
    tag "${method}"
    label 'process_medium'

    input:
    tuple path(dataset), path(csvs), path(rds), val(method)

    output:
    path "${method}.phip",  emit: dataset
    path rds,               emit: rds
    path "versions.yml",    emit: versions

    script:
    """
    dataset-add-layer.py --dataset ${dataset} --output ${method}.phip ${csvs}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch ${method}.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
