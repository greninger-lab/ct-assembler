nextflow.enable.dsl = 2
include { READ_CONSENSUS as BASELINE_MAPPING } from '../workflows/read_consensus'
include { READ_CONSENSUS as SHOVILL_MAPPING } from '../workflows/read_consensus'

params.benchmark_inputs = null
params.benchmark_reads = null
params.benchmark_contigs = null

workflow {
    if (!params.benchmark_inputs || !params.benchmark_reads || !params.benchmark_contigs)
        error 'Supply --benchmark_inputs, --benchmark_reads, --benchmark_contigs'
    def inputs = params.benchmark_inputs.toString()
    def read_dir = params.benchmark_reads.toString()
    def contig_dir = params.benchmark_contigs.toString()
    def paired_reads = [file("${read_dir}/CHIR_019C_trim_R1.fastq.gz", checkIfExists:true),
                        file("${read_dir}/CHIR_019C_trim_R2.fastq.gz", checkIfExists:true)]
    def baseline = [id:'baseline_CHIR_019C', single_end:false]
    def shovill = [id:'shovill_CHIR_019C', single_end:false]
    def helper = file("${projectDir}/../bin/gap_fill.py",checkIfExists:true)
    BASELINE_MAPPING(Channel.value([baseline, paired_reads]),
        Channel.value([baseline, file("${inputs}/baseline_CHIR_019C.hybrid.fasta",checkIfExists:true),
            file("${inputs}/baseline_CHIR_019C.hybrid.fasta.fai",checkIfExists:true),
            file("${inputs}/baseline_CHIR_019C.hybrid.dict",checkIfExists:true)]), 'gatk', true,
        Channel.value([baseline, file("${contig_dir}/baseline/contigs.fasta",checkIfExists:true)]), helper)
    SHOVILL_MAPPING(Channel.value([shovill, paired_reads]),
        Channel.value([shovill, file("${inputs}/shovill_CHIR_019C.hybrid.fasta",checkIfExists:true),
            file("${inputs}/shovill_CHIR_019C.hybrid.fasta.fai",checkIfExists:true),
            file("${inputs}/shovill_CHIR_019C.hybrid.dict",checkIfExists:true)]), 'gatk', true,
        Channel.value([shovill, file("${contig_dir}/shovill/contigs.fa",checkIfExists:true)]), helper)
}
