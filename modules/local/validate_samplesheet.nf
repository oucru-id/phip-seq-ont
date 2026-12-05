process VALIDATE_SAMPLESHEET {
    label 'process_single'

    input:
    path samplesheet

    output:
    path "validated_sample_table.csv", emit: csv
    path "sample_id_map.csv",          emit: id_map
    path "versions.yml",               emit: versions

    script:
    // The replicate grouping travels in the id map, so the hit caller can
    // require concordance across replicates without re-reading the table.
    def grouping = params.sample_grouping_col ? "--grouping-column '${params.sample_grouping_col}'" : ''
    """
    validate-samplesheet.py --samplesheet ${samplesheet} --output validated_sample_table.csv --id-map sample_id_map.csv --require-beads-only ${params.run_zscore_fit_predict} ${grouping}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    // Derived from the real sample table rather than invented, so that a stub
    // run still resolves the FASTQ paths and exercises the channel logic.
    """
    awk 'BEGIN{FS=OFS=","} NR==1{print "sample_id", \$0; next} {print NR-2, \$0}' ${samplesheet} > validated_sample_table.csv
    awk 'BEGIN{FS=OFS=","} NR==1{for(i=1;i<=NF;i++){if(\$i=="sample_ID") c=i}; print "sample_id","sample_ID","group"; next} {print NR-2, \$c, \$c}' ${samplesheet} > sample_id_map.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
