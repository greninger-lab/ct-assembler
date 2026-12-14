process READ_FILTER_COUNTS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    tuple val(meta), path(raw, stageAs:'raw/*'), path(host, stageAs:'host/*'), path(trimmed, stageAs:'trimmed/*'), path(target, stageAs:'target/*')
    path helper
    output:
    tuple val(meta), path("${meta.id}.read_filter.json"), emit: metrics
    tuple val(meta), path(target), eval('cat target_count.txt'), emit: assembly_reads
    tuple val(meta), path(trimmed), eval('cat mapping_count.txt'), emit: mapping_reads
    script:
    def args = [raw:raw,host:host,trimmed:trimmed,target:target].collect { key, value ->
        "--${key} " + (value instanceof List ? value : [value]).collect { "'${it}'" }.join(' ')
    }.join(' ')
    def host_db = "'" + params.kraken_host_db_mount.toString().replace("'", /'"'"'/) + "'"
    def standard_db = "'" + params.kraken_standard_db_mount.toString().replace("'", /'"'"'/) + "'"
    def options = (params.skip_host_removal ? '' : '--host-enabled ') +
        (params.skip_taxon_extraction ? '' : '--target-enabled ') +
        (params.kraken_include_parents ? '--include-parents' : '')
    """
    python3 ${helper} --sample ${meta.id} ${args} ${options} --taxid ${params.kraken_taxid} \\
        --host-database ${host_db} --standard-database ${standard_db}
    """
}

process EMPTY_ASSEMBLY_CONTIGS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    val meta
    output:
    tuple val(meta), path("${meta.id}.contigs.fasta"), emit: contigs
    script:
    """
    touch ${meta.id}.contigs.fasta
    """
}

process EMPTY_REFERENCE_DISTANCES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    val meta
    output:
    tuple val(meta), path("${meta.id}.reference_distances.tsv"), emit: distances
    script:
    """
    touch ${meta.id}.reference_distances.tsv
    """
}
