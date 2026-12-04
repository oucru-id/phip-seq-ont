process VALIDATE_PEPTIDE_TABLE {
    label 'process_single'

    input:
    path peptide_table

    output:
    path "validated_peptide_table.csv", emit: csv
    path "versions.yml",                emit: versions

    script:
    """
    validate-peptide-table.py --peptide-table ${peptide_table} --output validated_peptide_table.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    echo "peptide_id,oligo,peptide,Organism,Species" > validated_peptide_table.csv
    echo "0,aggAAACCCTTTGGG,KPL,Stub organism,Stub" >> validated_peptide_table.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
