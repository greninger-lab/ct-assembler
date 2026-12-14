process EXTRACT_PLASMID_BAM {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(meta), path(bam), path(bed)

    output:
    tuple val(meta), path("${meta.id}.plasmid.bam"), emit: bam

    script:
    """
    samtools index ${bam}
    samtools view -b -F 0xF04 -L ${bed} -o ${meta.id}.plasmid.bam ${bam}
    """
}
