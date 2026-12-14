process ANNOTATION_ALIGN {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(chromosome_bam,stageAs:'chromosome/*'), path(plasmid_bams,stageAs:'plasmid/??/*'), path(reference)
    path helper
    output:
    tuple val(meta), path("${meta.id}.annotation.aligned.bam"), emit: bam
    tuple val(meta), path("${meta.id}.annotation_mapping.json"), emit: metrics
    tuple val(meta), path("${meta.id}.annotation.bowtie2.log"), emit: log
    script:
    def plasmid_files=plasmid_bams instanceof List ? plasmid_bams : plasmid_bams ? [plasmid_bams] : []
    def plasmid_args=plasmid_files ? '--plasmid-bams '+plasmid_files.collect { "'${it}'" }.join(' ') : ''
    """
    python3 ${helper} --sample '${meta.id}' --chromosome-bam '${chromosome_bam}' \\
        ${plasmid_args} --reference '${reference}' --cpus ${task.cpus}
    """
}
