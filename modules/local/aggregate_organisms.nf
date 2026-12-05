process AGGREGATE_ORGANISMS {
    tag "${meta.id}"
    label 'process_low'

    input:
    tuple val(meta), path(tables)
    path id_map
    path public_epitopes

    output:
    tuple val(meta), path("*.peptide.ebs.csv.gz"),       emit: peptides
    tuple val(meta), path("*.organism.summary.csv.gz"),  emit: organisms
    path "versions.yml",                                 emit: versions

    script:
    // The public epitope list is optional. Without one, nothing is marked
    // public and the public summary columns are omitted; requiring it made
    // this stage unusable for anyone without such a list.
    def public_args = public_epitopes.name.startsWith('NO_FILE')
        ? ''
        : "--public-epitopes ${public_epitopes} --public-epitopes-col '${params.public_epitopes_col}'"
    def grouping = params.sample_grouping_col ? "--sample-grouping-col '${params.sample_grouping_col}'" : ''
    """
    aggregate-organisms.py --sample '${meta.id}' --id-map ${id_map} --dataset-prefix ${params.dataset_prefix} --max-overlap ${params.max_overlap} --zscore-threshold ${params.zscore_threshold} --org-column '${params.peptide_org_col}' --seq-column '${params.peptide_seq_col}' ${grouping} ${public_args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    echo "peptide,n_replicates,EBS,hit,sample,public" | gzip > ${meta.id}.peptide.ebs.csv.gz
    echo "sample,organism,n_hits_all,n_discordant_all,max_ebs_all,mean_ebs_all,n_hits_public,n_discordant_public,max_ebs_public,mean_ebs_public" | gzip > ${meta.id}.organism.summary.csv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
