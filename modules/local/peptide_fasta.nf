process PEPTIDE_FASTA {
    label 'process_single'

    input:
    path peptide_table

    output:
    path "peptides.fasta",              emit: fasta
    path "reference_peptide_table.csv", emit: peptide_table
    path "versions.yml",                emit: versions

    script:
    // The reference table emitted here is the peptide table restricted to the
    // sequences actually written to the FASTA. The dataset builder asserts
    // that the counts index matches the peptide table exactly, so filtering
    // the reference without filtering the table breaks the run.
    """
    peptide-fasta.py --peptide-table ${peptide_table} --output peptides.fasta --reference-table reference_peptide_table.csv --min-length ${params.min_reference_length}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    printf '>0\nAAACCCTTTGGG\n' > peptides.fasta
    cp ${peptide_table} reference_peptide_table.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
