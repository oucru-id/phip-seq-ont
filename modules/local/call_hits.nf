include { asFlag } from '../../subworkflows/local/utils_params.nf'

process CALL_HITS {
    label 'process_low'

    input:
    path zscore
    path id_map

    output:
    path "matrices/*.csv.gz", emit: matrices
    path "hits/*.csv.gz",     emit: per_sample
    path "versions.yml",      emit: versions

    script:
    // The single place that decides what counts as a hit. Previously the FDR
    // step, the FHIR report and the dashboard each applied their own cutoff.
    // Only the files written here are gzipped; the previous step also
    // re-compressed its staged z-score input and published it a second time.
    def concordance = asFlag(params.require_replicate_concordance)
        ? "--sample-groups ${id_map} --require-concordance"
        : ''
    """
    call-hits.py --zscore ${zscore} --rule ${params.hit_rule} --fdr-alpha ${params.fdr_alpha} --zscore-threshold ${params.zscore_threshold} --output-dir matrices --per-sample-dir hits ${concordance}
    gzip matrices/*.csv hits/*.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scipy: \$(python3 -c 'import scipy; print(scipy.__version__)')
        statsmodels: \$(python3 -c 'import statsmodels; print(statsmodels.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p matrices hits
    printf 'peptide_id,stub\\n0,False\\n' > matrices/significant_hits.csv
    printf 'id,stub\\n0,False\\n' > hits/stub.csv
    gzip matrices/*.csv hits/*.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        scipy: stub
    END_VERSIONS
    """
}
