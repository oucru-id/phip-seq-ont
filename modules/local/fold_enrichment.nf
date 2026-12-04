process FOLD_ENRICHMENT {
    label 'process_medium'

    input:
    path dataset

    output:
    path "fold_enr.phip", emit: dataset
    path "versions.yml",  emit: versions

    script:
    // Enrichment is a ratio against samples marked control_status 'library'.
    // The script says so loudly when there are none, because the table is
    // still written in that case and its name then promises more than it has.
    """
    normalize-dataset.py enrichment --input ${dataset} --output fold_enr.phip --data-table cpm

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch fold_enr.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
