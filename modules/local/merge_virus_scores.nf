process MERGE_VIRUS_SCORES {
    label 'process_single'

    input:
    path scores
    path id_map

    output:
    path "merged_scores.csv", emit: merged
    path "versions.yml",      emit: versions

    script:
    // Samples are taken from the score file names and ordered by the id map.
    // The previous version parsed those names as integers, which failed for
    // every file once samples were named.
    """
    merge-virus-scores.py --id-map ${id_map} --level ${params.virus_score_level} --output merged_scores.csv ${scores}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    printf '${params.virus_score_level},stub\nstub,0\n' > merged_scores.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
