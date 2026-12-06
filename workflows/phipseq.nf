/*
Main analysis flow.

Stages are wired by name, not by position: the previous version passed
DSOUT.out[1] into six downstream stages, which meant setting
--output_wide_csv false silently disabled hit calling, virus scoring, FHIR,
IEDB annotation, visualisation and the dashboard with no message at all.

Every optional stage is gated by its own flag, and each flag is actually read.
*/

include { IEDB      } from '../subworkflows/local/iedb.nf'
include { FHIR      } from '../subworkflows/local/fhir.nf'
include { VISUALIZE } from '../subworkflows/local/visualize.nf'
include { DASHBOARD } from '../subworkflows/local/dashboard.nf'
include { AGG       } from '../subworkflows/local/aggregate.nf'

include { INPUT_CHECK       } from '../subworkflows/local/input_check.nf'
include { PREPARE_REFERENCE } from '../subworkflows/local/prepare_reference.nf'
include { ALIGN_COUNT       } from '../subworkflows/local/align_count.nf'
include { MAKE_DATASET      } from '../subworkflows/local/make_dataset.nf'
include { NORMALIZE         } from '../subworkflows/local/normalize.nf'
include { EXPORT            } from '../subworkflows/local/export.nf'

include { CALL_HITS   } from '../modules/local/call_hits.nf'
include { VIRUS_SCORE } from '../modules/local/virus_score.nf'

include { asFlag; oligoMetadata } from '../subworkflows/local/utils_params.nf'

workflow PHIPSEQ {

    main:

    // Reads -> counts -> dataset -> normalised layers -> exported tables.
    INPUT_CHECK(file(params.sample_table, checkIfExists: true))
    PREPARE_REFERENCE(file(params.peptide_table, checkIfExists: true))

    ALIGN_COUNT(INPUT_CHECK.out.reads, PREPARE_REFERENCE.out.index)

    MAKE_DATASET(
        ALIGN_COUNT.out.counts,
        ALIGN_COUNT.out.stats,
        INPUT_CHECK.out.sample_table,
        PREPARE_REFERENCE.out.peptide_table
    )

    NORMALIZE(MAKE_DATASET.out.dataset)
    EXPORT(NORMALIZE.out.dataset, INPUT_CHECK.out.id_map)

    ch_wide   = EXPORT.out.wide
    ch_zscore = ch_wide.flatten().filter { path -> path.name.contains('zscore') }

    // Hit calling: the only place that decides what counts as a hit. Every
    // stage below reads its output, so the rule is applied consistently.
    // Per-sample hit files are named after the sample, so each one becomes a
    // [meta, file] pair directly, with no need to recover which file belongs
    // to which sample from the order they arrive in.
    ch_hits_matrix     = channel.value(file("${projectDir}/assets/NO_FILE_HITS", checkIfExists: true))
    ch_hits_per_sample = channel.empty()
    if (asFlag(params.run_zscore_fdr_analysis)) {
        CALL_HITS(ch_zscore, INPUT_CHECK.out.id_map)
        ch_hits_matrix = CALL_HITS.out.matrices
            .flatten()
            .filter { path -> path.name.startsWith('significant_hits') }
            .first()
        ch_hits_per_sample = CALL_HITS.out.per_sample
            .flatten()
            .map { path -> tuple([id: path.name.replaceFirst(/\.csv\.gz$/, '')], path) }
    }

    // Virus scores, collected across samples. When the stage is off an empty
    // list is passed on, so FHIR still runs without those observations
    // rather than being skipped without explanation.
    ch_virus_scores = channel.value([])
    if (asFlag(params.run_virus_score_analysis)) {
        VIRUS_SCORE(ch_hits_per_sample, file(oligoMetadata(params), checkIfExists: true))
        ch_virus_scores = VIRUS_SCORE.out.scores.map { meta, path -> path }.collect()
    }

    if (asFlag(params.run_iedb_annotation)) {
        IEDB(ch_zscore, ch_hits_per_sample, file(params.peptide_table, checkIfExists: true))
    }

    if (asFlag(params.output_fhir_report)) {
        FHIR(
            ch_zscore,
            file(params.peptide_table, checkIfExists: true),
            ch_virus_scores,
            ch_hits_matrix
        )
    }

    if (asFlag(params.run_visualization)) {
        VISUALIZE(
            ch_virus_scores,
            ch_zscore,
            INPUT_CHECK.out.id_map,
            file(params.peptide_table, checkIfExists: true)
        )
    }

    if (asFlag(params.run_streamlit)) {
        if (!asFlag(params.run_zscore_fdr_analysis)) {
            error "--run_streamlit needs --run_zscore_fdr_analysis: the dashboard shows called hits on the structures."
        }
        DASHBOARD(
            ch_hits_matrix,
            ch_zscore.first(),
            file(params.peptide_table, checkIfExists: true),
            file(params.pdb_dir, checkIfExists: true)
        )

        if (asFlag(params.deploy_streamlit)) {
            DASHBOARD.out.deploy_script.view { _script ->
                """
                Dashboard written to ${params.outdir}/streamlit_app/

                    cd ${params.outdir}/streamlit_app/
                    ./deploy_streamlit.sh        # serves on port ${params.streamlit_port}

                Set PHIPSEQ_OFFLINE=1 to stop it downloading absent structures.
                """.stripIndent()
            }
        }
    }

    // Organism-level summaries. This stage existed in the repository but was
    // never called by the entry workflow.
    if (asFlag(params.summarize_by_organism)) {
        AGG(EXPORT.out.wide, INPUT_CHECK.out.id_map)
    }
}
