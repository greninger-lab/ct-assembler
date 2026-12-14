process PREPARE_PLASMID_SCREEN {
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    path panel
    path helper
    output:
    path 'screen.fasta', emit: fasta
    script:
    """
    python3 ${helper} screen-panel --panel ${panel}
    """
}

process ALIGN_PLASMID_CANDIDATES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(target)
    path panel
    output:
    tuple val(meta), path("${meta.id}.candidates.paf"), emit: alignment
    script:
    """
    minimap2 -x asm5 -c --cs=long --secondary=no -t ${task.cpus} ${target} ${panel} > ${meta.id}.candidates.paf
    """
}

process CIRCULAR_PLASMID_REPORT {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(bam, stageAs:'linear/*'), path(bai, stageAs:'linear/*'), path(vcf, stageAs:'linear/*'), path(mask, stageAs:'linear/*'),
        path(rotated_bam, stageAs:'rotated/*'), path(rotated_bai, stageAs:'rotated/*'), path(rotated_vcf, stageAs:'rotated/*'), path(rotated_mask, stageAs:'rotated/*'),
        path(reference, stageAs:'reference/*'), path(selection), path(paf)
    path panel, stageAs:'panel/*'
    path helper
    path fasta_helper
    output:
    tuple val(meta), path("${meta.id}.plasmid.tsv"), emit: report
    tuple val(meta), path("${meta.id}.plasmid.consensus.fa"), emit: consensus
    tuple val(meta), path("${meta.id}.plasmid.identification.json"), emit: identification
    tuple val(meta), path("${meta.id}.plasmid.circular_depth.tsv"), path("${meta.id}.plasmid.circular_mask.bed"), emit: coverage
    script:
    """
    samtools depth -aa -s -J -G 0xF04 -q ${params.min_base_quality} -Q ${params.min_mapping_quality} ${bam} > linear.depth.tsv
    samtools depth -aa -s -J -G 0xF04 -q ${params.min_base_quality} -Q ${params.min_mapping_quality} ${rotated_bam} > rotated.depth.tsv
    samtools sort -n -O SAM ${bam} > linear.sam
    samtools sort -n -O SAM ${rotated_bam} > rotated.sam
    python3 ${helper} --sample ${meta.id} --reference ${reference} --selection ${selection} \\
        --linear-vcf ${vcf} --rotated-vcf ${rotated_vcf} --linear-mask ${mask} --rotated-mask ${rotated_mask} \\
        --linear-depth linear.depth.tsv --rotated-depth rotated.depth.tsv --linear-sam linear.sam --rotated-sam rotated.sam \\
        --panel ${panel} --paf ${paf} --min-depth ${params.min_depth} --min-mapq ${params.min_mapping_quality} \\
        --min-reads ${params.plasmid_min_reads} --min-breadth ${params.plasmid_min_breadth} \\
        --min-diagnostic-sites ${params.plasmid_min_diagnostic_sites} ${params.skip_dedup ? '--keep-duplicates' : ''}
    """
}
