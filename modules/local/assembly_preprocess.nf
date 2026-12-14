process PREPROCESS_ASSEMBLY_READS {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/shovill:1.4.2--hdfd78af_1'
    input:
    tuple val(meta), path(reads, stageAs: 'input_reads/*')
    path helper
    output:
    tuple val(meta), path('assembly_*.fastq.gz'), env(READ_LAYOUT), emit: reads
    tuple val(meta), path("${meta.id}.assembly_preprocess.json"), emit: metadata
    tuple val(meta), path("${meta.id}.assembly_preprocess.log"), emit: log
    script:
    def files = reads instanceof List ? reads : [reads]
    def read_args = files.collect { "'${it}'" }.join(' ')
    def options = (params.assembly_read_correction ? '--correction ' : '') + (params.assembly_read_merging ? '--merging' : '')
    """
    READ_LAYOUT=\$(python3 ${helper} --sample ${meta.id} --reads ${read_args} ${options} \\
        --genome-size ${params.assembly_genome_size} --threads ${task.cpus} \\
        --merge-min-overlap ${params.assembly_merge_min_overlap} \\
        --merge-max-overlap ${params.assembly_merge_max_overlap} \\
        --merge-max-mismatch ${params.assembly_merge_max_mismatch})
    """
}
