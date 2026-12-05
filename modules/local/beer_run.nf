process BEER_RUN {
    label 'process_high'
    conda 'bioconda::bioconductor-beer=1.14.1'
    container 'quay.io/biocontainers/bioconductor-beer:1.14.1--r45hdfd78af_0'

    input:
    tuple path(dataset), path(edger_csvs), path(rds), val(method)

    output:
    tuple path(dataset), path("beer*.csv"), path("PhIPData.rds"), val("BEER"), emit: result
    path "versions.yml",                                                       emit: versions

    script:
    // BEER samples an MCMC per non-control sample, so it is much slower than
    // edgeR. It continues from the object edgeR saved.
    """
    # The container runs as the host user with no home directory, so R would
    # try to create its cache under '/' and PhIPData would fail to load: its
    # .onLoad opens a BiocFileCache. Keep the cache in the task directory.
    export HOME="\$PWD"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export R_USER_CACHE_DIR="\$PWD/.cache"

    run-beer.R --threshold ${params.beer_probability_threshold}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        beer: \$(Rscript -e 'cat(as.character(packageVersion("beer")))')
    END_VERSIONS
    """

    stub:
    """
    printf 'peptide_id,0\n0,0\n' > beer_hits.csv
    printf 'peptide_id,0\n0,0\n' > beer_prob.csv
    touch PhIPData.rds
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        beer: stub
    END_VERSIONS
    """
}
