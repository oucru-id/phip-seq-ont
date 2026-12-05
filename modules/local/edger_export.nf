process EDGER_EXPORT {
    label 'process_medium'

    input:
    path dataset

    output:
    tuple path(dataset), path("dataset_*.csv"), emit: tables
    path "versions.yml",                        emit: versions

    script:
    // edgeR reads its own export rather than the published tables, because the
    // layers it produces are added back into this dataset by position, so the
    // columns must still be phippery's integer sample ids.
    """
    phippery to-wide-csv -o dataset ${dataset}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf 'peptide_id,0\n0,1\n' > dataset_counts.csv
    printf 'peptide_id,peptide_id\n0,0\n' > dataset_peptide_annotation_table.csv
    printf 'sample_id,control_status\n0,beads_only\n' > dataset_sample_annotation_table.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
