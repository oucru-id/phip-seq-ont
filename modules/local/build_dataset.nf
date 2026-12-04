process BUILD_DATASET {
    label 'process_medium'

    input:
    path counts_files
    path stats_files
    path sample_table
    path peptide_table

    output:
    path "data.phip",    emit: dataset
    path "versions.yml", emit: versions

    script:
    """
    merge-counts-stats.py -st ${sample_table} -pt ${peptide_table} -cfp "*.counts" -sfp "*.stats" -o data.phip

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch data.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
