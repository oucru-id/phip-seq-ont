/*
Export the dataset as CSV tables, with sample columns named after the samples.

The wide tables come out of phippery keyed by integer sample position, so they
pass through RELABEL_SAMPLES before anything else reads them. Every downstream
stage therefore sees sample_ID, and none of them has to reconstruct the
mapping from column or channel order.
*/

include { EXPORT_WIDE     } from '../../modules/local/export_wide.nf'
include { EXPORT_TALL     } from '../../modules/local/export_tall.nf'
include { EXPORT_BINARY   } from '../../modules/local/export_binary.nf'
include { RELABEL_SAMPLES } from '../../modules/local/relabel_samples.nf'

include { asFlag } from './utils_params.nf'

workflow EXPORT {
    take:
        dataset
        id_map

    main:
        wide     = Channel.empty()
        tall     = Channel.empty()
        binary   = Channel.empty()
        versions = Channel.empty()

        if (asFlag(params.output_wide_csv) || asFlag(params.summarize_by_organism)) {
            EXPORT_WIDE(dataset)
            RELABEL_SAMPLES(EXPORT_WIDE.out.tables, id_map)
            wide     = RELABEL_SAMPLES.out.tables
            versions = versions.mix(EXPORT_WIDE.out.versions, RELABEL_SAMPLES.out.versions)
        }

        if (asFlag(params.output_tall_csv)) {
            EXPORT_TALL(dataset)
            tall     = EXPORT_TALL.out.tables
            versions = versions.mix(EXPORT_TALL.out.versions)
        }

        if (asFlag(params.output_pickle_xarray)) {
            EXPORT_BINARY(dataset)
            binary   = EXPORT_BINARY.out.dataset
            versions = versions.mix(EXPORT_BINARY.out.versions)
        }

    emit:
        wide     = wide
        tall     = tall
        binary   = binary
        versions = versions
}
