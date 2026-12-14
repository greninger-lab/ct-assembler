process ANNOTATION_INDEX {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'
    input:
    tuple val(meta), path(bam)
    output:
    tuple val(meta), path("${meta.id}.annotation.bam"), path("${meta.id}.annotation.bam.bai"), emit: bam
    script:
    """
    cp ${bam} ${meta.id}.annotation.bam
    samtools index ${meta.id}.annotation.bam
    samtools quickcheck ${meta.id}.annotation.bam
    """
}
