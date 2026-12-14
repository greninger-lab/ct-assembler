process PREPARE_CIRCULAR_RECOVERY {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta),path(bam),path(bai),path(reference),path(vcf),path(mask),path(pre_mask),path(rejected),path(gvcf),path(reads)
    path helper
    path confidence_helper
    output:
    tuple val(meta),path("${meta.id}.circular.fasta"),path("${meta.id}.circular.fasta.fai"),path("${meta.id}.circular.dict"),
        path("${meta.id}.circular_1.fastq"),path("${meta.id}.circular_2.fastq"),path("${meta.id}.circular_single.fastq"),
        path("${meta.id}.circular.sites.bed"),path("${meta.id}.circular.prepare.json"),emit: prepared
    script:
    def read_args=reads ? (meta.single_end ? "--reads-1 ${reads}" : "--reads-1 ${reads[0]} --reads-2 ${reads[1]}") : ''
    """
    python3 ${helper} prepare --sample ${meta.id} --reference ${reference} --variants ${vcf} \\
        --rejected ${rejected} --source-gvcf ${gvcf} --mask ${mask} --preconfidence-mask ${pre_mask} \\
        --bam ${bam} ${read_args} --window ${params.consensus_circular_window} \\
        --indel-flank ${params.consensus_indel_flank} --min-gq ${params.consensus_min_gq} \\
        --min-depth ${params.min_depth} --min-fraction ${params.variant_af} --confidence-helper ${confidence_helper}
    samtools faidx ${meta.id}.circular.fasta
    """
}

process ALIGN_CIRCULAR_RECOVERY {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta),path(reference),path(fai),path(dict),path(r1),path(r2),path(single),path(sites),path(info)
    path helper
    path confidence_helper
    output:
    tuple val(meta),path("${meta.id}.circular.bam"),path("${meta.id}.circular.bam.bai"),emit: bam
    path "${meta.id}.circular.bowtie2.log",emit: log
    script:
    def dedup_command=params.skip_dedup ? "mv position_sorted.bam ${meta.id}.circular.bam" : "samtools markdup -r position_sorted.bam ${meta.id}.circular.bam"
    """
    set -euo pipefail
    if [ -s ${r1} ] || [ -s ${single} ]; then
        bowtie2-build --threads ${task.cpus} ${reference} circular_index > index.log 2>&1
        read_args=()
        if [ -s ${r1} ]; then read_args+=(-1 ${r1} -2 ${r2}); fi
        if [ -s ${single} ]; then read_args+=(-U ${single}); fi
        bowtie2 --very-sensitive --no-unal --threads ${task.cpus} -x circular_index \\
            "\${read_args[@]}" --rg-id ${meta.id} --rg SM:${meta.id} --rg PL:ILLUMINA \\
            2> ${meta.id}.circular.bowtie2.log | samtools sort -n -o name_sorted.bam
        samtools fixmate -m name_sorted.bam fixmate.bam
        samtools sort -o position_sorted.bam fixmate.bam
        ${dedup_command}
    else
        python3 ${helper} sam-header --sample ${meta.id} --reference ${reference} \\
            --confidence-helper ${confidence_helper} | samtools view -b -o ${meta.id}.circular.bam
        : > ${meta.id}.circular.bowtie2.log
    fi
    samtools index ${meta.id}.circular.bam
    """
}

process CALL_CIRCULAR_CONFIDENCE {
    tag "${meta.id}"
    label 'process_low'
    container 'community.wave.seqera.io/library/gatk4_gcnvkernel:e48d414933d188cd'
    input:
    tuple val(meta),path(bam),path(bai),path(reference),path(fai),path(dict),path(sites)
    path helper
    path confidence_helper
    output:
    tuple val(meta),path("${meta.id}.circular.g.vcf.gz"),emit: gvcf
    script:
    def memory=(task.memory.mega*0.8) as int
    def bands=[1,params.consensus_min_gq as int,99].findAll { it>0 }.unique().sort().collect { "--gvcf-gq-bands ${it}" }.join(' ')
    """
    if [ -s ${sites} ]; then
        gatk --java-options '-Xmx${memory}M -XX:-UsePerfData' HaplotypeCaller \\
            --input ${bam} --reference ${reference} --output ${meta.id}.circular.g.vcf.gz \\
            --sample-ploidy 1 --native-pair-hmm-threads ${task.cpus} \\
            --minimum-mapping-quality ${params.min_mapping_quality} --min-base-quality-score ${params.min_base_quality} \\
            --emit-ref-confidence GVCF ${bands} --intervals ${sites} --interval-padding 100 --tmp-dir .
    else
        python3 ${helper} empty-gvcf --sample ${meta.id} --reference ${reference} \\
            --output ${meta.id}.circular.g.vcf.gz --confidence-helper ${confidence_helper}
    fi
    """
}

process VALIDATE_CIRCULAR_RECOVERY {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta),path(vcf),path(tbi),path(reference),path(mask),path(rotated),path(sites),path(info),path(bam),path(bai),path(gvcf)
    path helper
    path confidence_helper
    output:
    tuple val(meta),path(vcf),path(tbi),path(reference),path("${meta.id}.circular_mask.bed"),emit: consensus_input
    tuple val(meta),path("${meta.id}.circular_recovery.json"),emit: metadata
    tuple val(meta),path("${meta.id}.circular_rescued.bed"),emit: rescued
    path "${meta.id}.circular_support.tsv",emit: support
    script:
    """
    {
        if [ -s ${sites} ]; then
            samtools mpileup -A -B -Q ${params.min_base_quality} -q ${Math.max(1,params.min_mapping_quality as int)} \\
                --ff 0xF04 -d 100000 -f ${rotated} -l ${sites} ${bam}
        fi
    } | python3 ${helper} validate --sample ${meta.id} --reference ${reference} \\
        --rotated-reference ${rotated} --prepared ${info} --mask ${mask} --gvcf ${gvcf} \\
        --confidence-helper ${confidence_helper}
    """
}
