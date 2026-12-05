process JOIN_ORGANISMS {
    label 'process_single'

    input:
    path "input/*"

    output:
    path "peptide.ebs.csv.gz",          emit: peptides
    path "organism.summary.csv.gz",     emit: organisms
    path "versions.yml",                emit: versions

    script:
    """
    join-organisms.py --input-dir input --output-dir .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    echo "peptide,sample" | gzip > peptide.ebs.csv.gz
    echo "sample,organism" | gzip > organism.summary.csv.gz
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
