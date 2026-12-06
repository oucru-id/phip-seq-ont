process FHIR_VALIDATE {
    label 'process_single'

    input:
    path bundles

    output:
    path "fhir_validation.json", emit: report
    path "versions.yml",         emit: versions

    script:
    // Structural checks only by default, which need no network: a bundle that
    // a server rejects halfway through is worse than one never produced.
    // Profile validation against an implementation guide needs the HL7
    // validator jar, which is supplied by --fhir_validator_jar.
    def jar = params.fhir_validator_jar ? "--validator-jar ${params.fhir_validator_jar}" : ''
    def ig  = params.fhir_ig ? "--implementation-guide '${params.fhir_ig}'" : ''
    def strict = params.fhir_validation_strict ? '--fail-on-error' : ''
    """
    fhir-validate.py ${bundles} --report fhir_validation.json ${jar} ${ig} ${strict}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/Python //')
    END_VERSIONS
    """

    stub:
    """
    echo '{"totals": {"bundles": 0, "errors": 0, "warnings": 0}}' > fhir_validation.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
