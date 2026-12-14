nextflow.enable.dsl=2
include { BUILD_HYBRID_REFERENCE } from '../modules/local/hybrid_assembly'
include { READ_CONSENSUS as BENCHMARK_MAPPING } from '../workflows/read_consensus'
include { PREPARE_ORIENTATION; ALIGN_ORIENTATION; ORIENT_CONSENSUS } from '../modules/local/orient_consensus'

workflow {
    def root="${projectDir}/.."
    ready=Channel.fromPath(params.benchmark_input,checkIfExists:true).splitCsv(header:true).map { row ->
        def meta=[id:row.id,single_end:false,denovo_assembler:row.assembler,alignment_preset:row.preset,source_sample:row.sample]
        [meta,[file(row.fastq_1,checkIfExists:true),file(row.fastq_2,checkIfExists:true)],
            file(row.contigs,checkIfExists:true),file(row.reference,checkIfExists:true),
            file(row.selection,checkIfExists:true),file(row.paf,checkIfExists:true)]
    }
    BUILD_HYBRID_REFERENCE(ready.map { meta,reads,contigs,ref,selection,paf -> [meta,contigs,ref,selection,paf] },
        file("${root}/bin/hybrid_reference.py",checkIfExists:true))
    BENCHMARK_MAPPING(ready.map { meta,reads,contigs,ref,selection,paf -> [meta,reads] },
        BUILD_HYBRID_REFERENCE.out.reference,'gatk',true,
        ready.map { meta,reads,contigs,ref,selection,paf -> [meta,contigs] },file("${root}/bin/gap_fill.py",checkIfExists:true))
    def helper=file("${root}/bin/orient_consensus.py",checkIfExists:true)
    PREPARE_ORIENTATION(BENCHMARK_MAPPING.out.fasta,file(params.orientation_reference,checkIfExists:true),helper)
    ALIGN_ORIENTATION(PREPARE_ORIENTATION.out.prepared)
    ORIENT_CONSENSUS(BENCHMARK_MAPPING.out.fasta.join(PREPARE_ORIENTATION.out.prepared).join(ALIGN_ORIENTATION.out.alignment)
        .map { meta,fa,target,ref,info,paf -> [meta,fa,ref,info,paf] },helper)
}
