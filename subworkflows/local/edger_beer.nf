/*
edgeR, and optionally BEER, as alternative enrichment callers.

These model the raw counts with a negative binomial, which is a stronger basis
for a p-value than standardising against a few control samples, and edgeR is
what upstream phip-flow runs by default.

The two are gated independently. Previously edgeR only ran through the BEER
branch, so --run_edgeR on its own did nothing at all.
*/

include { EDGER_EXPORT      } from '../../modules/local/edger_export.nf'
include { EDGER_RUN         } from '../../modules/local/edger_run.nf'
include { BEER_RUN          } from '../../modules/local/beer_run.nf'
include { DATASET_ADD_LAYER } from '../../modules/local/dataset_add_layer.nf'

include { asFlag } from './utils_params.nf'

workflow EDGER_BEER {
    take:
        dataset

    main:
        EDGER_EXPORT(dataset)
        EDGER_RUN(EDGER_EXPORT.out.tables)

        results  = EDGER_RUN.out.result
        versions = EDGER_EXPORT.out.versions.mix(EDGER_RUN.out.versions)

        // BEER continues from the object edgeR saved, so it can only add to
        // that chain, never replace it.
        if (asFlag(params.run_BEER)) {
            BEER_RUN(EDGER_RUN.out.result)
            results  = results.mix(BEER_RUN.out.result)
            versions = versions.mix(BEER_RUN.out.versions)
        }

        DATASET_ADD_LAYER(results)

    emit:
        datasets = DATASET_ADD_LAYER.out.dataset
        rds      = DATASET_ADD_LAYER.out.rds
        versions = versions.mix(DATASET_ADD_LAYER.out.versions)
}
