process PLASMID_MLST {
    tag "${meta.id}"
    label 'process_low'
    // The database is a container-mounted value; re-read it on every resume.
    cache false
    container 'quay.io/biocontainers/pymlst:2.3.2--pyhdfd78af_0'
    input:
    tuple val(meta), path(consensus), path(report)
    val database
    path helper
    output:
    tuple val(meta), path("${meta.id}.plasmid.mlst.json"), emit: metrics
    tuple val(meta), path("${meta.id}.plasmid.mlst.tsv"), emit: profile
    tuple val(meta), path("${meta.id}.plasmid.mlst.loci.tsv"), emit: loci
    tuple val(meta), path("${meta.id}.plasmid.mlst.alleles.fasta"), emit: alleles
    script:
    def database_arg = "'" + database.toString().replace("'", /'"'"'/) + "'"
    """
    python3 ${helper} --sample ${meta.id} --consensus ${consensus} --plasmid-report ${report} --database ${database_arg}
    """
}
