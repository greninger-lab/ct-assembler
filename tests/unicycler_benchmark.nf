nextflow.enable.dsl=2
include { DENOVO_UNICYCLER } from '../workflows/denovo_unicycler'

workflow {
    reads=Channel.fromPath(params.benchmark_input,checkIfExists:true).splitCsv(header:true).map { row ->
        [[id:row.sample,single_end:false],[file(row.fastq_1,checkIfExists:true),file(row.fastq_2,checkIfExists:true)],'raw_paired']
    }
    DENOVO_UNICYCLER(reads,file("${projectDir}/../bin/hybrid_reference.py",checkIfExists:true))
}
