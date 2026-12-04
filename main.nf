#!/usr/bin/env nextflow
/*
========================================================================
 oucru-id/phip-seq-ont
========================================================================
 PhIP-Seq analysis for Oxford Nanopore reads.
 Adapted from matsengrp/phip-flow (https://github.com/matsengrp/phip-flow).

 Documentation: https://phipseq-pipeline-docs.readthedocs.io
*/

nextflow.enable.dsl = 2

include { paramsSummaryLog    } from 'plugin/nf-schema'
include { validateParameters  } from 'plugin/nf-schema'
include { validateTypedParams } from './subworkflows/local/utils_params.nf'
include { PHIPSEQ             } from './workflows/phipseq.nf'

workflow {

    log.info """\
        PhIP-Seq nanopore analysis pipeline
        Developed by SPHERES OUCRU-ID
        Adapted from phip-flow (https://github.com/matsengrp/phip-flow)
        Version: ${workflow.manifest.version}
        """.stripIndent()

    if (params.validate_params) {
        validateParameters()
    }

    // Checks a JSON schema cannot express: retired parameter names, required
    // inputs, and rules that span several parameters.
    validateTypedParams(params)

    log.info paramsSummaryLog(workflow)

    PHIPSEQ()
}
