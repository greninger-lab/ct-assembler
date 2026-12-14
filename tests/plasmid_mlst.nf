nextflow.enable.dsl = 2
include { PLASMID_MLST } from '../modules/local/plasmid_mlst'
include { CONSENSUS_REPORTS } from '../modules/local/consensus_reports'

workflow {
    fixtures = Channel.fromPath("${params.fixtures}/*/report.tsv", checkIfExists: true)
        .map { report -> [[id: report.parent.name], report.parent.resolve('consensus.fa'), report] }
    PLASMID_MLST(fixtures, params.database.toString(), file("${projectDir}/../bin/plasmid_mlst.py"))
    records = PLASMID_MLST.out.metrics.map { meta, f -> [meta.id, 'plasmid_mlst', f] }
        .mix(Channel.fromPath("${params.fixtures}/*/*.metrics.json", checkIfExists:true)
            .map { f -> [f.parent.name, 'metrics', f] })
    bundle = records.collect(flat:false).map { items ->
        [items.collect { [sample:it[0],kind:it[1]] }, items.collect { it[2] }]
    }
    metadata = new groovy.json.JsonSlurper().parse(file(params.metadata).toFile())
    CONSENSUS_REPORTS(metadata.samples, bundle, file("${projectDir}/../bin/consensus_reports.py"), metadata.settings)
}
