/*
Read the sample table and turn it into a channel of [meta, fastq].

Sample identity travels in the meta map from here on. The previous version
re-derived it downstream from the order values arrived in a channel, which is
why several stages could pair a sample with another sample's data.

  meta.id       sample_ID from the table, used in logs and output names
  meta.phip_id  integer sample_id that phippery uses internally
  meta.control  control_status, so control samples can be told apart
*/

include { VALIDATE_SAMPLESHEET } from '../../modules/local/validate_samplesheet.nf'

workflow INPUT_CHECK {
    take:
        samplesheet

    main:
        VALIDATE_SAMPLESHEET(samplesheet)

        reads = VALIDATE_SAMPLESHEET.out.csv
            .splitCsv(header: true)
            .map { row ->
                def meta = [
                    id     : row.sample_ID ?: "sample_${row.sample_id}",
                    phip_id: row.sample_id as Integer,
                    control: row.control_status ?: 'empirical'
                ]
                def reads_root = params.reads_dir ?: workflow.launchDir
                def fastq = row.fastq_filepath.startsWith('/')
                    ? file(row.fastq_filepath, checkIfExists: true)
                    : file("${reads_root}/${row.fastq_filepath}", checkIfExists: true)
                tuple(meta, fastq)
            }

    emit:
        reads       = reads
        sample_table = VALIDATE_SAMPLESHEET.out.csv
        id_map      = VALIDATE_SAMPLESHEET.out.id_map
        versions    = VALIDATE_SAMPLESHEET.out.versions
}
