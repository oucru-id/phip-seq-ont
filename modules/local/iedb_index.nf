process IEDB_INDEX {
    label 'process_medium'

    input:
    path iedb_tsv

    output:
    path "iedb_epitopes.tsv.gz",     emit: index
    path "iedb_index_stats.json",    emit: stats
    path "versions.yml",             emit: versions

    script:
    // Runs once per run. The previous version read the full export, several
    // hundred megabytes, again for every sample.
    """
    iedb-index.py --iedb-tsv ${iedb_tsv} --min-length ${params.epitope_length_min} --max-length ${params.epitope_length_max} --output iedb_epitopes.tsv.gz --stats iedb_index_stats.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'epitope\tlength\tn_records\tsource_organisms\nACDEFGHIK\t9\t1\tStub\n' | gzip > iedb_epitopes.tsv.gz
    echo '{}' > iedb_index_stats.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
