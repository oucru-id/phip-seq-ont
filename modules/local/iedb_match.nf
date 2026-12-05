process IEDB_MATCH {
    label 'process_medium'

    input:
    path index
    path peptide_table

    output:
    path "peptide_epitope_matches.tsv.gz", emit: matches
    path "peptide_iedb_summary.tsv.gz",    emit: summary
    path "versions.yml",                   emit: versions

    script:
    // Which known epitopes a peptide contains does not depend on the sample,
    // so the matching runs once per library rather than once per sample.
    """
    iedb-match.py --index ${index} --peptide-table ${peptide_table} --sequence-column ${params.peptide_seq_col} --min-length ${params.epitope_length_min} --max-length ${params.epitope_length_max} --matches peptide_epitope_matches.tsv.gz --summary peptide_iedb_summary.tsv.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'peptide_id\tepitope_sequence\tstart_position\tend_position\tepitope_length\tepitope_source_organisms\n' | gzip > peptide_epitope_matches.tsv.gz
    printf 'peptide_id\tpeptide_sequence\tnum_epitope_matches\tnum_distinct_epitopes\tlongest_match_length\tis_novel\n' | gzip > peptide_iedb_summary.tsv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
