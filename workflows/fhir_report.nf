#!/usr/bin/env nextflow

nextflow.enable.dsl=2

process CREATE_FHIR {
    publishDir "${params.results}/fhir", mode: 'copy'

    input:
    path(zscore_data)
    path(peptide_table)
    path(virus_score_files)
    path(organization_metadata)
    path(practitioner_metadata)
    path(patient_metadata)
    path(specimen_metadata)

    output:
    path "fhir/*.fhir.json", emit: fhir_output
    path "versions.yml",     emit: versions

    script:
    // Identity and contact details are supplied at run time. A metadata file
    // that is not provided is staged as NO_FILE and simply left out, so the
    // bundle omits those elements rather than inventing them.
    def args = []
    if (organization_metadata.name != 'NO_FILE') args << "--organization-metadata ${organization_metadata}"
    if (practitioner_metadata.name != 'NO_FILE') args << "--practitioner-metadata ${practitioner_metadata}"
    if (patient_metadata.name      != 'NO_FILE') args << "--patient-metadata ${patient_metadata}"
    if (specimen_metadata.name     != 'NO_FILE') args << "--specimen-metadata ${specimen_metadata}"
    if (params.fhir_profile_base)                args << "--fhir-profile-base '${params.fhir_profile_base}'"
    if (params.fhir_identifier_system_base)      args << "--identifier-system-base '${params.fhir_identifier_system_base}'"
    """
    phipseq-fhir.py \\
        --zscore ${zscore_data} \\
        --peptide-table ${peptide_table} \\
        --virus-score-dir ./ \\
        --virus-score-min ${params.fhir_min_virus_score} \\
        --zscore-threshold ${params.zscore_threshold} \\
        --observations ${params.fhir_observations} \\
        --pipeline-version '${workflow.manifest.version ?: params.version}' \\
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

    main:
        def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)

        CREATE_FHIR(
            dump_wide_csv
                .flatten()
                .filter { path -> path.toString().contains('zscore') },
            peptide_table,
            virus_score_files,
            params.fhir_organization_metadata ? file(params.fhir_organization_metadata, checkIfExists: true) : no_file,
            params.fhir_practitioner_metadata ? file(params.fhir_practitioner_metadata, checkIfExists: true) : no_file,
            params.fhir_patient_metadata      ? file(params.fhir_patient_metadata,      checkIfExists: true) : no_file,
            params.fhir_specimen_metadata     ? file(params.fhir_specimen_metadata,     checkIfExists: true) : no_file
        )

    emit:
        fhir_output = CREATE_FHIR.out.fhir_output
        versions    = CREATE_FHIR.out.versions
}
