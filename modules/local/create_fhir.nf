process CREATE_FHIR {

    input:
    path(zscore_data)
    path(peptide_table)
    path(virus_score_files)
    path(hits_matrix)
    path(organization_metadata)
    path(practitioner_metadata)
    path(patient_metadata)
    path(specimen_metadata)

    output:
    path "fhir/*.fhir.json", emit: fhir_output
    path "versions.yml",     emit: versions

    script:
    // Identity and contact details are supplied at run time. A metadata slot
    // that is not provided is staged as its own NO_FILE placeholder and left
    // out, so the bundle omits those elements rather than inventing them.
    def args = []
    // The hits matrix comes from CALL_HITS, so FHIR applies the same rule as
    // every other stage. Without it the script falls back to the z-score
    // threshold alone.
    if (!hits_matrix.name.startsWith('NO_FILE')) args << "--hits ${hits_matrix}"
    if (!organization_metadata.name.startsWith('NO_FILE')) args << "--organization-metadata ${organization_metadata}"
    if (!practitioner_metadata.name.startsWith('NO_FILE')) args << "--practitioner-metadata ${practitioner_metadata}"
    if (!patient_metadata.name.startsWith('NO_FILE'))      args << "--patient-metadata ${patient_metadata}"
    if (!specimen_metadata.name.startsWith('NO_FILE'))     args << "--specimen-metadata ${specimen_metadata}"
    if (params.fhir_profile_base)           args << "--fhir-profile-base '${params.fhir_profile_base}'"
    if (params.fhir_identifier_system_base) args << "--identifier-system-base '${params.fhir_identifier_system_base}'"
    """
    phipseq-fhir.py \\
        --zscore ${zscore_data} \\
        --peptide-table ${peptide_table} \\
        --virus-score-dir ./ \\
        --virus-score-min ${params.fhir_min_virus_score} \\
        --zscore-threshold ${params.zscore_threshold} \\
        --observations ${params.fhir_observations} \\
        --pipeline-version '${workflow.manifest.version}' \\
        --output-dir fhir \\
        ${args.join(' ')}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p fhir
    echo '{"resourceType": "Bundle", "type": "transaction", "entry": []}' > fhir/stub.fhir.json
    printf '"%s":\\n    python: stub\\n' "${task.process}" > versions.yml
    """
}
