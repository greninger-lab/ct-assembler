process SUBSAMPLE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(meta), path(bam)
    val max_reads
    val seed

    output:
    tuple val(meta), path("${meta.id}.final.bam"), path("${meta.id}.final.bam.bai"), emit: bam
    path 'versions.yml', emit: versions

    script:
    """
    count=\$(samtools view -c -F 0xF04 ${bam})
    if [ ${max_reads} -gt 0 ] && [ \$count -gt ${max_reads} ]; then
        fraction=\$(awk -v n="\$count" -v cap=${max_reads} 'BEGIN { printf "%.12f", cap/n }')
        samtools view --subsample-seed ${seed} --subsample "\$fraction" \\
            -@ ${task.cpus} -F 0xF04 -b -o ${meta.id}.final.bam ${bam}
    else
        samtools view -@ ${task.cpus} -F 0xF04 -b -o ${meta.id}.final.bam ${bam}
    fi
    samtools index -@ ${task.cpus} ${meta.id}.final.bam
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
