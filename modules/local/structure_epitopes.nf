process STRUCTURE_EPITOPES {
    label 'process_single'

    input:
    path hits
    path zscore
    path peptide_table
    path pdb_dir

    output:
    path "epitope_data.csv", emit: epitope_data
    path "pdb_files",        emit: structures
    path "*_epitopes.json",  emit: summaries, optional: true
    path "versions.yml",     emit: versions

    script:
    // Hits come from the hit calling stage, so the structures highlight the
    // same peptides the virus scores and the FHIR report count.
    """
    structure-epitopes.py --hits ${hits} --zscore ${zscore} --peptide-table ${peptide_table} --pdb-dir ${pdb_dir} --structure-dir pdb_files --output epitope_data.csv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: \$(python3 -c 'import pandas; print(pandas.__version__)')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p pdb_files
    printf 'pdb_id,peptide_id,sample,start,end,length,zscore,sequence\\n' > epitope_data.csv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        pandas: stub
    END_VERSIONS
    """
}
