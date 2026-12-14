process OMPA_LOCATE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    tuple val(meta), path(consensus)
    path database
    path helper
    output:
    tuple val(meta), path(consensus), path("${meta.id}.ompa.location.json"), path("${meta.id}.ompa.bed"), eval('cat has_locus.txt'), emit: prepared
    tuple val(meta), path("${meta.id}.ompa.locus.fasta"), emit: locus
    script:
    """
    python3 ${helper} locate --sample ${meta.id} --consensus ${consensus} --database ${database} \\
        --min-callable ${params.ompa_min_callable_fraction} --min-identity ${params.ompa_min_identity}
    """
}

process OMPA_PILEUP {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(bam), path(consensus), path(location), path(bed)
    output:
    tuple val(meta), path("${meta.id}.ompa.pileup"), emit: pileup
    script:
    """
    samtools index ${bam}
    samtools faidx ${consensus}
    samtools mpileup -B -q ${params.min_mapping_quality} -Q ${params.min_base_quality} -d 0 \\
        -f ${consensus} -l ${bed} ${bam} > ${meta.id}.ompa.pileup
    """
}

process EMPTY_OMPA_PILEUP {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    val meta
    output:
    tuple val(meta), path("${meta.id}.ompa.pileup"), emit: pileup
    script:
    """
    touch ${meta.id}.ompa.pileup
    """
}

process OMPA_FINALIZE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    tuple val(meta), path(location), path(pileup)
    path helper
    output:
    tuple val(meta), path("${meta.id}.ompa.typing.json"), emit: metrics
    tuple val(meta), path("${meta.id}.ompa.typing.tsv"), emit: summary
    script:
    """
    python3 ${helper} finalize --sample ${meta.id} --location ${location} --pileup ${pileup} \\
        --min-depth ${params.ompa_min_depth} --min-af ${params.ompa_min_allele_fraction} \\
        --min-sites ${params.ompa_min_diagnostic_sites} --min-fraction ${params.ompa_min_diagnostic_fraction} \\
        --mixed-min-sites ${params.ompa_mixed_min_sites} ${params.ompa_sample_aware_markers ? '' : '--catalogue-markers-only'}
    """
}
