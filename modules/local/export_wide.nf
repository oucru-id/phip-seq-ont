process EXPORT_WIDE {
    label 'process_medium'

    input:
    path dataset

    output:
    path "*.csv.gz",     emit: tables
    path "versions.yml", emit: versions

    script:
    """
    phippery to-wide-csv -o ${params.dataset_prefix} ${dataset}
    gzip *.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'peptide_id,0\n0,1.0\n' > ${params.dataset_prefix}_zscore.csv
    printf 'peptide_id,0\n0,1.0\n' > ${params.dataset_prefix}_counts.csv
    gzip *.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
