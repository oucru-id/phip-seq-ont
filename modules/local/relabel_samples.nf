process RELABEL_SAMPLES {
    label 'process_single'

    input:
    path tables
    path id_map

    output:
    path "relabelled/*.csv.gz", emit: tables
    path "versions.yml",        emit: versions

    script:
    // Exported matrices are keyed by phippery's integer sample position.
    // Renaming them to sample_ID once here means no later stage has to infer
    // which column belongs to which sample from channel or column order.
    """
    relabel-samples.py --id-map ${id_map} --output-dir relabelled ${tables}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p relabelled
    for table in ${tables}
    do
        cp "\$table" "relabelled/\$(basename \$table)"
    done
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
