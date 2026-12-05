/*
Per-organism summaries of enriched epitopes, per sample.

This stage existed in the repository but was never called by the entry
workflow, so it had not run at all. Samples are fanned out from the published
sample id map; a separate process used to read the exported sample table and
emit a list of names for the same purpose.
*/

include { AGGREGATE_ORGANISMS } from '../../modules/local/aggregate_organisms.nf'
include { JOIN_ORGANISMS      } from '../../modules/local/join_organisms.nf'

workflow AGG {
    take:
        wide     // the exported wide tables, collected
        id_map   // sample_id_map.csv

    main:
        def no_epitopes = file("${projectDir}/assets/NO_FILE_EPITOPES", checkIfExists: true)
        epitopes = params.public_epitopes_csv
            ? file(params.public_epitopes_csv, checkIfExists: true)
            : no_epitopes

        // One task per replicate group, each given every wide table. The unit
        // is the group, not the sample: the whole point of this stage is to
        // combine replicates of the same subject.
        groups = id_map
            .splitCsv(header: true)
            .map { row -> (row.group ?: row.sample_ID) as String }
            .unique()
            .map { group -> [id: group] }

        AGGREGATE_ORGANISMS(
            groups.combine(wide.collect().map { files -> [files] }),
            id_map,
            epitopes
        )

        JOIN_ORGANISMS(
            AGGREGATE_ORGANISMS.out.peptides
                .map { meta, file -> file }
                .mix(AGGREGATE_ORGANISMS.out.organisms.map { meta, file -> file })
                .collect()
        )

    emit:
        peptides  = JOIN_ORGANISMS.out.peptides
        organisms = JOIN_ORGANISMS.out.organisms
        versions  = AGGREGATE_ORGANISMS.out.versions.mix(JOIN_ORGANISMS.out.versions)
}
