process MAKE_GAP_TILES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(contigs)
    path helper
    output:
    tuple val(meta), path("${meta.id}.gap_tiles.fasta"), emit: tiles
    script:
    """
    python3 ${helper} tiles --sample ${meta.id} --contigs ${contigs}
    """
}

process ALIGN_GAP_TILES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(tiles), path(reference)
    output:
    tuple val(meta), path("${meta.id}.gap_tiles.paf"), emit: alignments
    script:
    """
    minimap2 -x asm5 -c --cs=long --secondary=yes -N 100 -p 0.5 -t ${task.cpus} \\
        ${reference} ${tiles} > ${meta.id}.gap_tiles.paf
    """
}

process ALIGN_REFERENCE_REPEATS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(reference)
    output:
    tuple val(meta), path("${meta.id}.reference_repeats.paf"), emit: alignments
    script:
    """
    minimap2 -x asm5 -D -P -c --cs=long -t ${task.cpus} \\
        ${reference} ${reference} > ${meta.id}.reference_repeats.paf
    """
}

process REFINE_CONSENSUS_MASK {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(fai), path(dict), path(vcf), path(tbi), path(mask), path(low_depth), path(rejected), path(tiles), path(paf), path(repeat_paf)
    path helper
    output:
    tuple val(meta), path(vcf), path(tbi), path(fasta), path("${meta.id}.gap_filled_mask.bed"), emit: consensus_input
    tuple val(meta), path("${meta.id}.gap_fill.json"), emit: metadata
    tuple val(meta), path("${meta.id}.gap_filled_positions.bed"), emit: filled
    tuple val(meta), path("${meta.id}.reference_repeat_candidates.bed"), emit: reference_candidates
    tuple val(meta), path("${meta.id}.tandem_repeat_candidates.bed"), emit: tandem_candidates
    script:
    def repeat_args = repeat_paf ? "--reference-repeats ${repeat_paf}" : ''
    def tandem_args = params.gap_fill_tandem_repeats ? '--tandem-repeats' : ''
    """
    python3 ${helper} candidates --reference ${fasta} --tiles ${tiles} --paf ${paf} \\
        --low-depth ${low_depth} --rejected ${rejected} --min-mapq ${params.min_mapping_quality} \\
        --min-identity ${params.gap_fill_min_identity} --variants ${vcf} ${repeat_args} ${tandem_args}
    mv reference_repeat_candidates.bed ${meta.id}.reference_repeat_candidates.bed
    mv tandem_repeat_candidates.bed ${meta.id}.tandem_repeat_candidates.bed
    : > shared.pileup
    : > unique.pileup
    if [ -s shared_repeat.bed ]; then
        samtools mpileup -B -Q ${params.min_base_quality} -q 0 --ff 0xF04 -d 100000 \\
            -f ${fasta} -l shared_repeat.bed ${bam} > shared.pileup
    fi
    if [ -s unique_contig.bed ]; then
        samtools mpileup -B -Q ${params.min_base_quality} -q ${params.min_mapping_quality} --ff 0xF04 -d 100000 \\
            -f ${fasta} -l unique_contig.bed ${bam} > unique.pileup
    fi
    cat shared.pileup unique.pileup \\
        | python3 ${helper} refine --sample ${meta.id} --reference ${fasta} --mask ${mask} \\
            --low-depth ${low_depth} --rejected ${rejected} --candidates gap_candidates.json \\
            --min-depth ${params.min_depth} --min-fraction ${params.gap_fill_min_fraction}
    """
}
