process CALL_HAPLOID_GATK {
    tag "${meta.id}"
    label 'process_low'
    container 'community.wave.seqera.io/library/gatk4_gcnvkernel:e48d414933d188cd'
    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(fai), path(dict), path(intervals)
    output:
    tuple val(meta), path("${meta.id}.raw.vcf.gz"), emit: vcf
    tuple val(meta), path("${meta.id}.raw.vcf.gz.tbi"), emit: tbi
    path 'versions.yml', emit: versions
    script:
    def region = intervals ? "--intervals ${intervals}" : ''
    def memory = (task.memory.mega * 0.8) as int
    """
    gatk --java-options '-Xmx${memory}M -XX:-UsePerfData' HaplotypeCaller \\
        --input ${bam} --output ${meta.id}.raw.vcf.gz --reference ${fasta} \\
        --sample-ploidy 1 --native-pair-hmm-threads ${task.cpus} \\
        --minimum-mapping-quality ${params.min_mapping_quality} \\
        --min-base-quality-score ${params.min_base_quality} ${region} --tmp-dir .
    printf 'gatk4: %s\\n' "\$(gatk --version 2>&1 | head -n1)" > versions.yml
    """
}

process CALL_HAPLOID_PARABRICKS {
    tag "${meta.id}"
    label 'process_gpu'
    container { params.parabricks_container }
    accelerator (params.parabricks_gpus as int)
    cpus { params.parabricks_cpus as int }
    memory { params.parabricks_memory }
    containerOptions '--gpus all'
    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(fai), path(dict), path(intervals)
    output:
    tuple val(meta), path("${meta.id}.raw.vcf.gz"), emit: vcf
    path 'versions.yml', emit: versions
    script:
    def region = intervals ? "--interval-file ${intervals}" : ''
    """
    pbrun haplotypecaller --ref ${fasta} --in-bam ${bam} --out-variants ${meta.id}.raw.vcf.gz \\
        --ploidy 1 --num-gpus ${params.parabricks_gpus} \\
        --minimum-mapping-quality ${params.min_mapping_quality} \\
        --min-base-quality-score ${params.min_base_quality} ${region} --tmp-dir .
    printf 'parabricks: %s\\n' "\$(pbrun haplotypecaller --version 2>&1 | head -n1)" > versions.yml
    """
}
