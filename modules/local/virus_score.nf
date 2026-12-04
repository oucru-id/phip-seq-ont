process VIRUS_SCORE {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(hits)
    path peptide_table

    output:
    tuple val(meta), path("${meta.id}.scores.csv"),      emit: scores
    tuple val(meta), path("${meta.id}.assignments.csv"), emit: assignments
    path "versions.yml",                                 emit: versions

    script:
    // The assignments file records, for every hit peptide, which virus it was
    // credited to and whether it counted. Greedy assignment means a peptide
    // shared between viruses goes to whichever is visited first, and that is
    // otherwise invisible in the scores.
    """
    virus-score.py --hits ${hits} --peptide-table ${peptide_table} --level ${params.virus_score_level} --epitope-len ${params.virus_score_epitope_len} --output ${meta.id}.scores.csv --details ${meta.id}.assignments.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf '${params.virus_score_level},${meta.id}\nstub,0\n' > ${meta.id}.scores.csv
    printf 'peptide_id,${params.virus_score_level},counted\n' > ${meta.id}.assignments.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
