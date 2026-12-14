process DATABASE_PROVENANCE {
    label 'process_low'
    cache false
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    val bakta
    val mlst
    val plasmid
    path helper
    output:
    path 'database_provenance.json', emit: provenance
    script:
    def quote = { value -> "'" + value.toString().replace("'", /'"'"'/) + "'" }
    def args = (bakta ? "--bakta ${quote(bakta)} " : '') + (mlst ? "--mlst-dir ${quote(mlst)} " : '') + (plasmid ? "--plasmid ${quote(plasmid)}" : '')
    """
    python3 ${helper} ${args}
    """
}
