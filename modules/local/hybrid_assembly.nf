process PREPARE_CHROMOSOME_PANEL {
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    path panel
    path helper
    output:
    path 'chromosomes.fasta', emit: panel
    script:
    """
    python3 ${helper} prepare-panel --panel ${panel}
    """
}

process SKETCH_CHROMOSOME_PANEL {
    label 'process_low'
    container 'quay.io/biocontainers/mash:2.3--hf85e966_11'
    input:
    path panel
    output:
    path 'chromosomes.msh', emit: sketch
    script:
    """
    mash sketch -i -k 21 -s 10000 -p ${task.cpus} -o chromosomes ${panel}
    """
}

process MATCH_CHROMOSOME_READS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mash:2.3--hf85e966_11'
    input:
    tuple val(meta), path(reads)
    path sketch
    output:
    tuple val(meta), path("${meta.id}.reference_distances.tsv"), emit: distances
    script:
    def read_files = reads instanceof List ? reads : [reads]
    def stream = read_files.collect { it.name.endsWith('.gz') ? "gzip -cd '${it}'" : "cat '${it}'" }.join('\n')
    """
    {
    ${stream}
    } | mash sketch -r -m 2 -k 21 -s 10000 -p ${task.cpus} -o query -
    mash dist ${sketch} query.msh > ${meta.id}.reference_distances.tsv
    """
}

process SELECT_CHROMOSOME {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(distances)
    path panel
    tuple path(fallback, stageAs: 'fallback/*'), path(fai, stageAs: 'fallback/*'), path(dict, stageAs: 'fallback/*')
    path helper
    output:
    tuple val(meta), path('selected.fasta'), path("${meta.id}.selection.json"), emit: selected
    script:
    """
    python3 ${helper} select --sample ${meta.id} --panel ${panel} --fallback ${fallback} \\
        --distances ${distances} --max-distance ${params.reference_max_mash_distance} \\
        --max-pvalue ${params.reference_max_mash_pvalue} --min-hashes ${params.reference_min_shared_hashes} \\
        --query-source ${params.reference_read_source == 'target' && !params.skip_taxon_extraction ? 'ct_extracted' : 'host_filtered_trimmed'}
    """
}

process ALIGN_CONTIGS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(contigs), path(reference), path(selection)
    output:
    tuple val(meta), path("${meta.id}.contigs.paf"), emit: alignments
    path 'versions.yml', emit: versions
    script:
    def preset = params.hybrid_alignment_preset
    if (!(preset in ['asm5','asm10','asm20'])) error '--hybrid_alignment_preset must be asm5, asm10 or asm20'
    """
    minimap2 -x ${preset} -c --cs=long --secondary=no -t ${task.cpus} ${reference} ${contigs} > ${meta.id}.contigs.paf
    printf 'minimap2: %s\\n' "\$(minimap2 --version)" > versions.yml
    """
}

process BUILD_HYBRID_REFERENCE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(contigs), path(reference), path(selection), path(paf)
    path helper
    output:
    tuple val(meta), path("${meta.id}.hybrid.fasta"), path("${meta.id}.hybrid.fasta.fai"), path("${meta.id}.hybrid.dict"), emit: reference
    tuple val(meta), path("${meta.id}.hybrid.json"), emit: metadata
    tuple val(meta), path("${meta.id}.hybrid_segments.tsv"), emit: segments
    script:
    def preset = meta.alignment_preset ?: params.hybrid_alignment_preset
    if (!(preset in ['asm5','asm10','asm20'])) error 'Hybrid alignment preset must be asm5, asm10 or asm20'
    """
    python3 ${helper} hybrid --sample ${meta.id} --contigs ${contigs} --reference ${reference} \\
        --selection ${selection} --paf ${paf} --alignment-preset ${preset} --denovo-assembler ${meta.denovo_assembler ?: params.denovo_assembler} --min-mapq ${params.hybrid_min_mapq} \\
        --min-identity ${params.hybrid_min_identity} --min-alignment ${params.hybrid_min_alignment} \\
        --max-indel ${params.hybrid_max_indel}
    samtools faidx ${meta.id}.hybrid.fasta
    samtools dict -o ${meta.id}.hybrid.dict ${meta.id}.hybrid.fasta
    """
}


process PREPARE_BRIDGE_TILES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(contigs)
    path helper
    output:
    tuple val(meta), path("${meta.id}.anchor_tiles.fasta"), path("${meta.id}.anchor_tiles.json"), emit: tiles
    script:
    """
    python3 ${helper} tiles --contigs ${contigs} --output ${meta.id}.anchor_tiles.fasta --info ${meta.id}.anchor_tiles.json
    """
}

process ALIGN_BRIDGE_TILES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(tiles), path(info), path(reference), path(selection)
    output:
    tuple val(meta), path("${meta.id}.anchor_tiles.paf"), path(info), emit: anchors
    script:
    """
    if [ -s ${tiles} ]; then
        minimap2 -x asm20 -c --cs=long -N 5 -t ${task.cpus} ${reference} ${tiles} > ${meta.id}.anchor_tiles.paf
    else
        : > ${meta.id}.anchor_tiles.paf
    fi
    """
}

process PROPOSE_DIVERGENT_CONTIGS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(contigs), path(reference), path(selection), path(paf), path(anchors), path(info)
    path helper
    output:
    tuple val(meta), path("${meta.id}.bridge_proposals.json"), path('bridges'), emit: proposals
    script:
    """
    python3 ${helper} propose --contigs ${contigs} --reference ${reference} --paf ${paf} \\
        --anchors-paf ${anchors} --tile-info ${info} --defer-local-alignment \\
        --min-mapq ${params.hybrid_min_mapq} --min-identity ${params.hybrid_min_identity} \\
        --min-alignment ${params.hybrid_min_alignment} --output ${meta.id}.bridge_proposals.json
    """
}

process ALIGN_DIVERGENT_BRIDGES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(proposals), path(bridges)
    output:
    tuple val(meta), path(proposals), path("${meta.id}.bridges.paf"), emit: alignments
    script:
    """
    : > ${meta.id}.bridges.paf
    for candidate in ${bridges}/*.candidate.fasta; do
        [ -f "\$candidate" ] || continue
        template="\${candidate%.candidate.fasta}.template.fasta"
        minimap2 -x asm20 -c --cs=long --secondary=no -t ${task.cpus} \\
            -z 10000,10000 -r 5000 -A 2 -B 3 -O 5,50 -E 2,1 --end-bonus 1000 \\
            "\$template" "\$candidate" >> ${meta.id}.bridges.paf
    done
    """
}

process VALIDATE_DIVERGENT_CONTIGS {
    tag "${meta.id}"
    label 'process_high'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(contigs), path(reference), path(selection), path(paf), path(proposals), path(bridges), path(reads)
    path helper
    output:
    tuple val(meta), path("${meta.id}.validated_contigs.paf"), emit: alignments
    tuple val(meta), path("${meta.id}.bridge_validation.json"), emit: report
    script:
    def read_files = reads instanceof List ? reads : [reads]
    """
    python3 ${helper} validate --proposals ${proposals} --reference ${reference} --paf ${paf} \\
        --bridge-paf ${bridges} --contigs ${contigs} --reads ${read_files.join(' ')} --cpus ${task.cpus} \\
        --read-source ${meta.bridge_read_source ?: 'host_filtered_trimmed'} \\
        --output ${meta.id}.validated_contigs.paf --report ${meta.id}.bridge_validation.json
    """
}
