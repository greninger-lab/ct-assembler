process CALL_REFERENCE_CONFIDENCE {
    tag "${meta.id}"
    label 'process_low'
    container 'community.wave.seqera.io/library/gatk4_gcnvkernel:e48d414933d188cd'
    input:
    tuple val(meta),path(bam),path(bai),path(fasta),path(fai),path(dict)
    output:
    tuple val(meta),path("${meta.id}.confidence.g.vcf.gz"),path("${meta.id}.confidence.g.vcf.gz.tbi"),emit: gvcf
    path 'versions.yml',emit: versions
    script:
    def memory=(task.memory.mega*0.8) as int
    def bands=[1,params.consensus_min_gq as int,99].findAll { it>0 }.unique().sort()
        .collect { "--gvcf-gq-bands ${it}" }.join(' ')
    """
    gatk --java-options '-Xmx${memory}M -XX:-UsePerfData' HaplotypeCaller \\
        --input ${bam} --output ${meta.id}.confidence.g.vcf.gz --reference ${fasta} \\
        --sample-ploidy 1 --native-pair-hmm-threads ${task.cpus} \\
        --minimum-mapping-quality ${params.min_mapping_quality} \\
        --min-base-quality-score ${params.min_base_quality} \\
        --emit-ref-confidence GVCF ${bands} --tmp-dir .
    printf 'gatk4: %s\\n' "\$(gatk --version 2>&1 | head -n1)" > versions.yml
    """
}

process CONSENSUS_CONFIDENCE_MASK {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta),path(vcf),path(tbi),path(fasta),path(fai),path(bam),path(bai),path(gvcf),path(gtbi),path(mask),path(rescued)
    path helper
    output:
    tuple val(meta),path(vcf),path(tbi),path(fasta),path("${meta.id}.confidence_mask.bed"),emit: consensus_input
    tuple val(meta),path("${meta.id}.confidence.json"),emit: metrics
    tuple val(meta),path("${meta.id}.confidence_added_mask.bed"),emit: added_mask
    tuple val(meta),path("${meta.id}.confidence_rejections.tsv"),emit: rejections
    path 'confidence_prepared.json',emit: prepared
    path 'confidence_reference_sites.bed',emit: sites
    tuple val(meta),path("${meta.id}.confidence_indel_flank_sites.bed"),emit: indel_sites
    path 'versions.yml',emit: versions
    script:
    def rescue=rescued ? "--rescued ${rescued}" : ''
    """
    python3 ${helper} prepare --sample ${meta.id} --reference ${fasta} --variants ${vcf} \\
        --gvcf ${gvcf} --mask ${mask} ${rescue} --min-gq ${params.consensus_min_gq} \\
        --min-depth ${params.min_depth} --min-fraction ${params.variant_af} \\
        --min-variant-quality ${params.min_variant_quality} --indel-flank ${params.consensus_indel_flank} \\
        --min-mapping-quality ${params.min_mapping_quality} --min-base-quality ${params.min_base_quality}
    {
        if [ -s confidence_reference_sites.bed ]; then
            samtools mpileup -A -B -Q ${params.min_base_quality} -q ${Math.max(1,params.min_mapping_quality as int)} \\
                --ff 0xF04 -d 100000 -f ${fasta} -l confidence_reference_sites.bed ${bam}
        fi
    } | python3 ${helper} finish --sample ${meta.id} --reference ${fasta} \\
        --prepared confidence_prepared.json --sites confidence_reference_sites.bed \\
        --mask confidence_pre_pileup_mask.bed --original-mask ${mask}
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | cut -d' ' -f2)
        python: \$(python3 --version 2>&1 | cut -d' ' -f2)
    END_VERSIONS
    """
}


process RESOLVE_ACCEPTED_DELETIONS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta),path(vcf),path(tbi),path(reference),path(mask),path(low_depth),path(rejected)
    path helper
    output:
    tuple val(meta),path(vcf),path(tbi),path(reference),path("${meta.id}.deletion_resolved_mask.bed"),emit: consensus_input
    tuple val(meta),path("${meta.id}.deletion_resolution.json"),emit: metadata
    tuple val(meta),path("${meta.id}.deletion_resolved_positions.bed"),emit: resolved
    script:
    """
    python3 ${helper} deletions --sample ${meta.id} --reference ${reference} --variants ${vcf} \
        --mask ${mask} --low-depth ${low_depth} --rejected ${rejected} \
        --min-gq ${params.consensus_min_gq} --min-depth ${params.min_depth} \
        --min-fraction ${params.variant_af} --min-variant-quality ${params.min_variant_quality}
    """
}

process MERGE_CONSENSUS_QC {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta),path(confidence),path(deletions),path(circular),path(rejections),path(rescued)
    path helper
    output:
    tuple val(meta),path("${meta.id}.consensus_qc.json"),emit: metrics
    script:
    def confidence_arg=confidence ? "--confidence ${confidence}" : ''
    def deletion_arg=deletions ? "--deletions ${deletions}" : ''
    def circular_arg=circular ? "--circular ${circular}" : ''
    def rejection_arg=rejections ? "--confidence-rejections ${rejections}" : ''
    def rescue_arg=rescued ? "--rescued ${rescued}" : ''
    """
    python3 ${helper} merge --sample ${meta.id} ${confidence_arg} ${deletion_arg} ${circular_arg} ${rejection_arg} ${rescue_arg}
    """
}
