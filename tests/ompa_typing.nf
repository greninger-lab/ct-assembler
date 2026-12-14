nextflow.enable.dsl=2
include { ROBUST_OMPA_TYPING } from '../workflows/ompa_typing'
include { CONSENSUS_REPORTS } from '../modules/local/consensus_reports'

workflow {
    entries=Channel.fromPath(params.input).splitCsv(header:true)
    consensus=entries.map { row -> [[id:row.sample,single_end:!row.fastq_2,called:row.called=='true'],file(row.consensus)] }
    reads=entries.map { row -> [[id:row.sample,single_end:!row.fastq_2,called:row.called=='true'],row.fastq_2 ? [file(row.fastq_1),file(row.fastq_2)] : [file(row.fastq_1)]] }
    ROBUST_OMPA_TYPING(consensus,reads,file(params.database))
    records=ROBUST_OMPA_TYPING.out.metrics.map { meta, f -> [meta.id,'ompa_robust',f] }
        .mix(Channel.fromPath("${params.fixtures}/*/*.metrics.json").map { f -> [f.parent.name,'metrics',f] })
    bundle=records.collect(flat:false).map { items -> [items.collect { [sample:it[0],kind:it[1]] },items.collect { it[2] }] }
    metadata=new groovy.json.JsonSlurper().parse(file(params.metadata).toFile())
    CONSENSUS_REPORTS(metadata.samples,bundle,file("${projectDir}/../bin/consensus_reports.py"),metadata.settings)
}
