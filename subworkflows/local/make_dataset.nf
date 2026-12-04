/*
Collect per-sample counts into the xarray dataset the analysis stages read.

The counts and stats files are named by phip_id, which is what the dataset
builder matches them to the sample table on.
*/

include { BUILD_DATASET    } from '../../modules/local/build_dataset.nf'
include { REPLICATE_COUNTS } from '../../modules/local/replicate_counts.nf'

include { asFlag } from './utils_params.nf'

workflow MAKE_DATASET {
    take:
        counts         // [meta, counts]
        stats          // [meta, stats]
        sample_table
        peptide_table

    main:
        BUILD_DATASET(
            counts.map { meta, file -> file }.collect(),
            stats.map { meta, file -> file }.collect(),
            sample_table,
            peptide_table
        )

        dataset  = BUILD_DATASET.out.dataset
        versions = BUILD_DATASET.out.versions

        if (asFlag(params.replicate_sequence_counts)) {
            REPLICATE_COUNTS(dataset)
            dataset  = REPLICATE_COUNTS.out.dataset
            versions = versions.mix(REPLICATE_COUNTS.out.versions)
        }

    emit:
        dataset  = dataset
        versions = versions
}
