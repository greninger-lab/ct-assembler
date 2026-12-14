nextflow.enable.dsl=2
include { DENOVO_UNICYCLER } from '../workflows/denovo_unicycler'

workflow {
    reads=Channel.fromPath(params.input).splitCsv(header:true).map { row ->
        def files=[row.fastq_1,row.fastq_2,row.fastq_3].findAll { it }.collect { file(it,checkIfExists:true) }
        [[id:row.sample,single_end:row.single_end=='true'],files,row.layout]
    }
    DENOVO_UNICYCLER(reads,file("${projectDir}/../bin/hybrid_reference.py"))
}
