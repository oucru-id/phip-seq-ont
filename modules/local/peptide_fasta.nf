process PEPTIDE_FASTA {
    label 'process_single'

    input:
    path peptide_table

    output:
    path "peptides.fasta", emit: fasta
    path "versions.yml",   emit: versions

    script:
    """
    peptide-fasta.py --peptide-table ${peptide_table} --output peptides.fasta --min-length ${params.min_reference_length}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf '>0\nAAACCCTTTGGG\n' > peptides.fasta
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
