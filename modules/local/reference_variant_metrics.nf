process REFERENCE_VARIANT_METRICS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(bam), path(bai), path(coverage)
    path helper
    output:
    tuple val(meta), path("${meta.id}.variant_metrics.json"), emit: metrics
    script:
    """
    samtools view -c -F 0xF04 ${bam} > variant_reads.txt
    python3 ${helper} variant-metrics --sample ${meta.id} --coverage ${coverage} \\
        --mapped-count variant_reads.txt --min-callable ${params.min_final_called_fraction}
    """
}
