process SPLIT_ANNOTATIONS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(fasta), path(gff), path(genbank), path(bam), path(bai)
    path helper
    output:
    tuple val(meta), path('chromosome/*'), emit: chromosome
    tuple val(meta), path('plasmid/*'), optional: true, emit: plasmid
    tuple val(meta), path("${meta.id}.annotation_exports.json"), emit: manifest
    script:
    """
    python3 ${helper} --sample ${meta.id} --fasta ${fasta} --gff ${gff} \\
        --genbank ${genbank} --bam ${bam}
    """
}
