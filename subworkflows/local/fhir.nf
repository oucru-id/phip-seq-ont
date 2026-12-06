/*
FHIR reporting: one Bundle per sample, checked before anyone loads it.

Identity and contact details come from metadata CSVs at run time, so nothing
identifying lives in this repository, and an element with no value supplied is
omitted rather than invented. Hit status comes from the hit calling stage, so
the Observations agree with the virus scores.
*/

include { CREATE_FHIR   } from '../../modules/local/create_fhir.nf'
include { FHIR_VALIDATE } from '../../modules/local/fhir_validate.nf'

include { asFlag } from './utils_params.nf'

workflow FHIR {
    take:
        zscore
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
            zscore.first(),
            peptide_table,
            virus_score_files,
            hits_matrix,
            params.fhir_organization_metadata ? file(params.fhir_organization_metadata, checkIfExists: true) : no_org,
            params.fhir_practitioner_metadata ? file(params.fhir_practitioner_metadata, checkIfExists: true) : no_prac,
            params.fhir_patient_metadata      ? file(params.fhir_patient_metadata,      checkIfExists: true) : no_patient,
            params.fhir_specimen_metadata     ? file(params.fhir_specimen_metadata,     checkIfExists: true) : no_specimen
        )

        report   = Channel.empty()
        versions = CREATE_FHIR.out.versions

        if (asFlag(params.run_fhir_validation)) {
            FHIR_VALIDATE(CREATE_FHIR.out.fhir_output.collect())
            report   = FHIR_VALIDATE.out.report
            versions = versions.mix(FHIR_VALIDATE.out.versions)
        }

    emit:
        bundles  = CREATE_FHIR.out.fhir_output
        report   = report
        versions = versions
}
