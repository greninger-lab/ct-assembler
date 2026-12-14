nextflow.enable.dsl=2
include { KRAKEN2_KRAKEN2; KRAKEN2_KRAKEN2 as KRAKEN2_REMOVE_HUMAN } from '../modules/nf-core/kraken2/kraken2/main'
include { KRAKEN2_EXTRACT } from '../modules/local/kraken2_extract'
include { READ_FILTER_COUNTS } from '../modules/local/read_filter_counts'

workflow {
    reads=Channel.fromPath(params.input).splitCsv(header:true).map { row ->
        [[id:row.sample,single_end:!row.fastq_2],row.fastq_2 ? [file(row.fastq_1),file(row.fastq_2)] : [file(row.fastq_1)]]
    }
    KRAKEN2_REMOVE_HUMAN(reads,params.kraken_host_db_mount.toString(),true,false)
    host=KRAKEN2_REMOVE_HUMAN.out.unclassified_reads_fastq
    KRAKEN2_KRAKEN2(host,params.kraken_standard_db_mount.toString(),false,true)
    KRAKEN2_EXTRACT(host.join(KRAKEN2_KRAKEN2.out.classified_reads_assignment).join(KRAKEN2_KRAKEN2.out.report),
                   params.kraken_taxid as long,params.kraken_include_parents)
    READ_FILTER_COUNTS(reads.join(host).join(host).join(KRAKEN2_EXTRACT.out.extracted_fastqs),
                       file("${projectDir}/../bin/read_filter_metrics.py"))
}
