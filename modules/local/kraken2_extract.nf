process KRAKEN2_EXTRACT {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/jefffurlong/krakentools@sha256:e8d995f55b16de74a2e0e56b76410a25d08646ca8706db8d03f1f9ba532a5c9e'
    input:
    tuple val(meta), path(reads), path(assignment), path(report)
    val taxid
    val include_parents
    output:
    tuple val(meta), path("${meta.id}.target{,_1,_2}.fastq.gz"), emit: extracted_fastqs
    script:
    def files = reads instanceof List ? reads : [reads]
    def read_args = meta.single_end ? "-s '${files[0]}'" : "-s '${files[0]}' -s2 '${files[1]}'"
    def outputs = meta.single_end ? "${meta.id}.target.fastq" : "${meta.id}.target_1.fastq ${meta.id}.target_2.fastq"
    def output_args = meta.single_end ? "-o ${outputs}" : "-o ${meta.id}.target_1.fastq -o2 ${meta.id}.target_2.fastq"
    def parents = include_parents ? '--include-parents' : ''
    """
    if [ -s '${assignment}' ]; then
        python3 /usr/share/KrakenTools/extract_kraken_reads.py \\
            -k '${assignment}' -r '${report}' ${read_args} ${output_args} \\
            -t ${taxid} --include-children ${parents} --fastq-output
    else
        touch ${outputs}
    fi
    gzip -n ${outputs}
    """
}
