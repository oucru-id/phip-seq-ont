/*
The Streamlit dashboard: enriched peptides shown on protein structures.

This step assembles the dashboard; it does not serve it. Serving is a manual
step, which deploy_streamlit.sh prints instructions for, because a long-lived
web server does not belong inside a batch pipeline task.
*/

include { STRUCTURE_EPITOPES } from '../../modules/local/structure_epitopes.nf'
include { DASHBOARD_BUNDLE   } from '../../modules/local/dashboard_bundle.nf'

workflow DASHBOARD {
    take:
        hits           // wide hits matrix
        zscore         // wide z-score matrix
        peptide_table
        pdb_dir

    main:
        STRUCTURE_EPITOPES(hits, zscore, peptide_table, pdb_dir)
        DASHBOARD_BUNDLE(
            STRUCTURE_EPITOPES.out.epitope_data,
            STRUCTURE_EPITOPES.out.structures,
            file("${projectDir}/assets/streamlit", checkIfExists: true)
        )

        versions = STRUCTURE_EPITOPES.out.versions.mix(DASHBOARD_BUNDLE.out.versions)

    emit:
        epitope_data  = STRUCTURE_EPITOPES.out.epitope_data
        streamlit_app = DASHBOARD_BUNDLE.out.app
        deploy_script = DASHBOARD_BUNDLE.out.deploy_script
        versions      = versions
}
