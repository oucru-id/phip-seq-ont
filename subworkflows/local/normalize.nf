/*
Add the normalised layers to the dataset, then merge them into one object.

Each layer is computed from the counts independently and merged at the end,
which is why the steps can run in parallel.
*/

include { NORMALIZE_CPM          } from '../../modules/local/normalize_cpm.nf'
include { NORMALIZE_SIZE_FACTORS } from '../../modules/local/normalize_size_factors.nf'
include { FOLD_ENRICHMENT        } from '../../modules/local/fold_enrichment.nf'
include { ZSCORE_FIT_PREDICT     } from '../../modules/local/zscore_fit_predict.nf'
include { DATASET_MERGE          } from '../../modules/local/dataset_merge.nf'

include { EDGER_BEER } from './edger_beer.nf'

include { asFlag } from './utils_params.nf'

workflow NORMALIZE {
    take:
        dataset

    main:
        NORMALIZE_CPM(dataset)
        NORMALIZE_SIZE_FACTORS(dataset)

        layers = NORMALIZE_CPM.out.dataset.mix(NORMALIZE_SIZE_FACTORS.out.dataset)
        versions = NORMALIZE_CPM.out.versions.mix(NORMALIZE_SIZE_FACTORS.out.versions)

        // Fold enrichment and z-scores are both computed from the CPM layer.
        if (asFlag(params.run_cpm_enr_workflow)) {
            FOLD_ENRICHMENT(NORMALIZE_CPM.out.dataset)
            layers   = layers.mix(FOLD_ENRICHMENT.out.dataset)
            versions = versions.mix(FOLD_ENRICHMENT.out.versions)
        }

        if (asFlag(params.run_zscore_fit_predict) || asFlag(params.summarize_by_organism)) {
            ZSCORE_FIT_PREDICT(NORMALIZE_CPM.out.dataset)
            layers   = layers.mix(ZSCORE_FIT_PREDICT.out.dataset)
            versions = versions.mix(ZSCORE_FIT_PREDICT.out.versions)
        }

        // edgeR, and optionally BEER, add their own layers. Gated independently:
        // previously edgeR only ran through the BEER branch.
        if (asFlag(params.run_edgeR) || asFlag(params.run_BEER)) {
            EDGER_BEER(dataset)
            layers   = layers.mix(EDGER_BEER.out.datasets)
            versions = versions.mix(EDGER_BEER.out.versions)
        }

        DATASET_MERGE(layers.collect())

    emit:
        dataset  = DATASET_MERGE.out.dataset
        versions = versions.mix(DATASET_MERGE.out.versions)
}
