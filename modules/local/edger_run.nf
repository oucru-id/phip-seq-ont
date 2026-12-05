process EDGER_RUN {
    label 'process_medium'
    conda 'bioconda::bioconductor-beer=1.14.1'
    container 'quay.io/biocontainers/bioconductor-beer:1.14.1--r45hdfd78af_0'

    input:
    tuple path(dataset), path(tables)

    output:
    tuple path(dataset), path("edgeR*.csv"), path("PhIPData.rds"), val("edgeR"), emit: result
    path "versions.yml",                                                        emit: versions

    script:
    // runEdgeR is a beer function, so beer must load even when BEER itself is
    // not run. beer 1.2.0--r42, which this used to use, cannot load at all.
    """
    # The container runs as the host user with no home directory, so R would
    # try to create its cache under '/' and PhIPData would fail to load: its
    # .onLoad opens a BiocFileCache. Keep the cache in the task directory.
    export HOME="\$PWD"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export R_USER_CACHE_DIR="\$PWD/.cache"

    run-edger.R --threshold ${params.edgeR_threshold}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        beer: \$(Rscript -e 'cat(as.character(packageVersion("beer")))')
        edgeR: \$(Rscript -e 'cat(as.character(packageVersion("edgeR")))')
        PhIPData: \$(Rscript -e 'cat(as.character(packageVersion("PhIPData")))')
    END_VERSIONS
    """

    stub:
    """
    printf 'peptide_id,0\n0,0\n' > edgeR_hits.csv
    printf 'peptide_id,0\n0,0\n' > edgeR_logfc.csv
    printf 'peptide_id,0\n0,0\n' > edgeR_logpval.csv
    touch PhIPData.rds
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        beer: stub
    END_VERSIONS
    """
}
