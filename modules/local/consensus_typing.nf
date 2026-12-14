process CONSENSUS_MLST {
    tag "${meta.id}"
    label 'process_low'
    cache false
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    tuple val(meta), path(consensus)
    val database
    path helper
    output:
    tuple val(meta), path("${meta.id}.chlamydiales.mlst.tsv"), emit: generic
    tuple val(meta), path("${meta.id}.ctrachomatis.mlst.tsv"), emit: ct
    tuple val(meta), path("${meta.id}.mlst.json"), emit: metrics
    script:
    def database_arg = "'" + database.toString().replace("'", /'"'"'/) + "'"
    """
    if [ ! -r ${database_arg}/chlamydiales ] || [ ! -r ${database_arg}/c.trachomatis ]; then
        printf 'MLST databases are not readable inside the task container: %s\\n' ${database_arg} >&2
        exit 1
    fi
    claMLST search ${database_arg}/chlamydiales ${consensus} > ${meta.id}.chlamydiales.mlst.tsv
    claMLST search ${database_arg}/c.trachomatis ${consensus} > ${meta.id}.ctrachomatis.mlst.tsv
    python3 ${helper} --sample ${meta.id} --ct ${meta.id}.ctrachomatis.mlst.tsv \\
        --chlamydiales ${meta.id}.chlamydiales.mlst.tsv --database ${database_arg}
    """
}
