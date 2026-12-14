nextflow.enable.dsl = 2
include { ALIGN_CONTIGS; BUILD_HYBRID_REFERENCE } from '../modules/local/hybrid_assembly'
include { READ_CONSENSUS as BENCHMARK_MAPPING } from '../workflows/read_consensus'
include { PREPARE_ORIENTATION; ALIGN_ORIENTATION; ORIENT_CONSENSUS } from '../modules/local/orient_consensus'
params.benchmark_input = null

workflow {
    if (!params.benchmark_input) error 'Supply --benchmark_input polishing.samples.csv'
    def root = "${projectDir}/.."
    def input = Channel.fromPath(params.benchmark_input,checkIfExists:true).splitCsv(header:true)
    def ready = input.map { row ->
        def meta = [id:row.id, single_end:false]
        [meta, [file(row.fastq_1,checkIfExists:true),file(row.fastq_2,checkIfExists:true)],
            file(row.contigs,checkIfExists:true),file(row.reference,checkIfExists:true),file(row.selection,checkIfExists:true)]
    }
    def contig_input = ready.map { meta, reads, contigs, reference, selection -> [meta,contigs,reference,selection] }
    ALIGN_CONTIGS(contig_input)
    BUILD_HYBRID_REFERENCE(contig_input.join(ALIGN_CONTIGS.out.alignments),file("${root}/bin/hybrid_reference.py",checkIfExists:true))
    BENCHMARK_MAPPING(ready.map { meta, reads, contigs, reference, selection -> [meta,reads] },
        BUILD_HYBRID_REFERENCE.out.reference,'gatk',true,
        ready.map { meta, reads, contigs, reference, selection -> [meta,contigs] },file("${root}/bin/gap_fill.py",checkIfExists:true))
    def helper = file("${root}/bin/orient_consensus.py",checkIfExists:true)
    PREPARE_ORIENTATION(BENCHMARK_MAPPING.out.fasta,file(params.orientation_reference,checkIfExists:true),helper)
    ALIGN_ORIENTATION(PREPARE_ORIENTATION.out.prepared)
    ORIENT_CONSENSUS(BENCHMARK_MAPPING.out.fasta.join(PREPARE_ORIENTATION.out.prepared).join(ALIGN_ORIENTATION.out.alignment)
        .map { meta,fa,target,reference,info,paf -> [meta,fa,reference,info,paf] },helper)
}
