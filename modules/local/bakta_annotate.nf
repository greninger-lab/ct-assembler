process BAKTA_ANNOTATE {
    tag "${meta.id}"
    label 'process_high'
    container 'quay.io/biocontainers/bakta:1.12.2--pyhdfd78af_0'

    input:
    tuple val(meta), path(consensus)
    val database

    output:
    tuple val(meta), path("${meta.id}.gff3"), emit: gff
    tuple val(meta), path("${meta.id}.gbff"), emit: gbff
    tuple val(meta), path("${meta.id}.fna"), emit: fna
    tuple val(meta), path("${meta.id}.faa"), emit: faa
    tuple val(meta), path("${meta.id}.ffn"), emit: ffn
    tuple val(meta), path("${meta.id}.tsv"), emit: tsv
    tuple val(meta), path("${meta.id}.txt"), emit: txt
    tuple val(meta), path("${meta.id}.json"), emit: json
    path 'versions.yml', emit: versions

    script:
    // REPORT_INPUTS assigns sample-based sequence IDs before annotation.
    // Preserve those IDs in Bakta exports and the downstream annotation BAM.
    def database_arg = "'" + database.toString().replace("'", /'"'"'/) + "'"
    """
    if [ ! -d ${database_arg} ]; then
        printf 'Bakta database is not accessible inside the task container: %s\\n' ${database_arg} >&2
        exit 1
    fi
    export MPLCONFIGDIR=\$PWD/.matplotlib
    bakta --db ${database_arg} --output annotation --force --prefix ${meta.id} \\
        --genus Chlamydia --species trachomatis --gram '?' --partial \\
        --keep-contig-headers --threads ${task.cpus} --skip-plot ${consensus}
    cp annotation/${meta.id}.{gff3,gbff,fna,faa,ffn,tsv,txt,json} .
    printf 'bakta: %s\\n' "\$(bakta --version)" > versions.yml
    """
}
