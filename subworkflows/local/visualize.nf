/*
Interactive heatmaps of virus scores and per-peptide z-scores.

Every input here is keyed by name: score files by sample, z-score columns by
sample, peptides by id. The previous version keyed all three by position, and
the first of those broke outright once samples were named.
*/

include { MERGE_VIRUS_SCORES       } from '../../modules/local/merge_virus_scores.nf'
include { PLOT_VIRUS_SCORE_HEATMAP } from '../../modules/local/plot_virus_score_heatmap.nf'
include { PLOT_ZSCORE_HEATMAP      } from '../../modules/local/plot_zscore_heatmap.nf'

workflow VISUALIZE {
    take:
        virus_scores   // all <sample>.scores.csv files, collected
        zscore         // wide z-score matrix
        id_map         // sample_id_map.csv
        peptide_table

    main:
        MERGE_VIRUS_SCORES(virus_scores, id_map)
        PLOT_VIRUS_SCORE_HEATMAP(MERGE_VIRUS_SCORES.out.merged)
        PLOT_ZSCORE_HEATMAP(zscore, peptide_table)

        versions = MERGE_VIRUS_SCORES.out.versions
            .mix(PLOT_VIRUS_SCORE_HEATMAP.out.versions, PLOT_ZSCORE_HEATMAP.out.versions)

    emit:
        merged_scores       = MERGE_VIRUS_SCORES.out.merged
        virus_score_heatmap = PLOT_VIRUS_SCORE_HEATMAP.out.html
        zscore_heatmap      = PLOT_ZSCORE_HEATMAP.out.html
        versions            = versions
}
