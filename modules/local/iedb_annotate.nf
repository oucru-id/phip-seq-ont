process IEDB_ANNOTATE {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(hits)
    path zscore
    path summary
    path matches
    path peptide_table

    output:
    tuple val(meta), path("${meta.id}_annotated_peptides.csv"),   emit: annotated
    tuple val(meta), path("${meta.id}_significant_epitopes.csv"), emit: significant
    tuple val(meta), path("${meta.id}_novel_peptides.csv"),       emit: novel
    tuple val(meta), path("${meta.id}_annotation_summary.txt"),   emit: summary
    path "versions.yml",                                          emit: versions

    script:
    """
    iedb-annotate.py --sample '${meta.id}' --hits ${hits} --zscore ${zscore} --summary ${summary} --matches ${matches} --peptide-table ${peptide_table} --organism-column ${params.peptide_org_col}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.id}_annotated_peptides.csv ${meta.id}_significant_epitopes.csv ${meta.id}_novel_peptides.csv ${meta.id}_annotation_summary.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
