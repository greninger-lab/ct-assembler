nextflow.enable.dsl = 2
params.input = null
params.input_csv = null
params.indir = null
params.truncate_sample_names = true
include { INPUT_READS } from '../workflows/input_reads'

workflow {
    INPUT_READS()
    INPUT_READS.out.reads.map { meta, reads ->
        [sample: meta.id, single_end: meta.single_end, reads: reads.collect { it.name }]
    }.collect(flat: false).view { items -> 'INPUT_JSON=' + groovy.json.JsonOutput.toJson(items) }
}
