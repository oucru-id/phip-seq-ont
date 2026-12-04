#!/usr/bin/env nextflow

nextflow.enable.dsl=2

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

workflow FHIR {
    take:
        dump_wide_csv
        peptide_table
        virus_score_files
        hits_matrix

    main:
        // Nextflow refuses to stage two inputs with the same filename in one
        // task, so each optional metadata slot gets its own placeholder.
        def no_org      = file("${projectDir}/assets/NO_FILE_ORGANIZATION", checkIfExists: true)
        def no_prac     = file("${projectDir}/assets/NO_FILE_PRACTITIONER", checkIfExists: true)
        def no_patient  = file("${projectDir}/assets/NO_FILE_PATIENT", checkIfExists: true)
        def no_specimen = file("${projectDir}/assets/NO_FILE_SPECIMEN", checkIfExists: true)

        CREATE_FHIR(
            dump_wide_csv
                .flatten()
                .filter { path -> path.name.contains('zscore') },
            peptide_table,
            virus_score_files,
            hits_matrix,
            params.fhir_organization_metadata ? file(params.fhir_organization_metadata, checkIfExists: true) : no_org,
            params.fhir_practitioner_metadata ? file(params.fhir_practitioner_metadata, checkIfExists: true) : no_prac,
            params.fhir_patient_metadata      ? file(params.fhir_patient_metadata,      checkIfExists: true) : no_patient,
            params.fhir_specimen_metadata     ? file(params.fhir_specimen_metadata,     checkIfExists: true) : no_specimen
        )

    emit:
        fhir_output = CREATE_FHIR.out.fhir_output
        versions    = CREATE_FHIR.out.versions
}
