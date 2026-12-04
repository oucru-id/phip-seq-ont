process ZSCORE_FIT_PREDICT {
    label 'process_medium'

    input:
    path dataset

    output:
    path "fit_predict_zscore.phip", emit: dataset
    path "versions.yml",            emit: versions

    script:
    """
    zscore-fit-predict.py --input ${dataset} --output fit_predict_zscore.phip --data-table cpm --min-peptides-per-bin ${params.zscore_min_peptides_per_bin} --lower-quantile ${params.zscore_lower_quantile} --upper-quantile ${params.zscore_upper_quantile}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: \$(python3 -c 'import phippery; print(phippery.__version__)')
    END_VERSIONS
    """

    stub:
    """
    touch fit_predict_zscore.phip
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        phippery: stub
    END_VERSIONS
    """
}
