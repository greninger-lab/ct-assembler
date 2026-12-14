nextflow.enable.dsl=2
include { READ_CONSENSUS as TEST_MAPPING } from '../workflows/read_consensus'
include { PREPARE_REFERENCE } from '../modules/local/prepare_reference'
params.test_contigs=null

workflow {
    PREPARE_REFERENCE(file(params.test_reference,checkIfExists:true))
    meta=[id:'TOY',single_end:false]
    references=Channel.value([meta]).combine(PREPARE_REFERENCE.out.reference)
    reads=Channel.value([meta,[file(params.test_r1,checkIfExists:true),file(params.test_r2,checkIfExists:true)]])
    contigs=params.test_contigs ? Channel.value([meta,file(params.test_contigs,checkIfExists:true)]) : Channel.empty()
    TEST_MAPPING(reads,references,'gatk',true,contigs,params.gap_filling_enabled ? file("${projectDir}/../bin/gap_fill.py",checkIfExists:true) : [])
}
