process EXPORT_TALL {
    label 'process_medium'

    input:
    path dataset

    output:
    path "*.csv.gz",     emit: tables
    path "versions.yml", emit: versions

    script:
    """
    phippery to-tall-csv -o ${params.dataset_prefix}-tall.csv ${dataset}
    gzip *.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'peptide_id,sample_id,counts\n0,0,1\n' > ${params.dataset_prefix}-tall.csv
    gzip *.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
