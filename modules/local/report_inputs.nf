process REPORT_INPUTS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'

    input:
    tuple val(meta), path(consensus), path(raw_stats), path(trim_stats), path(aligned_bam), path(final_bam), path(bai), path(coverage), path(fai), path(vcf), path(plasmid_report), path(plasmid_consensus)
    path helper
    val settings

    output:
    tuple val(meta), path("${meta.id}.metrics.json"), emit: metrics
    tuple val(meta), path('annotation.fasta'), emit: annotation, optional: true
    tuple val(meta), path('genome_typing.fasta'), emit: genome_typing, optional: true
    tuple val(meta), env(HAS_CALLED), emit: called

    script:
    def optional = plasmid_report ? "--plasmid-report '${plasmid_report}' --plasmid-consensus '${plasmid_consensus}'" : ''
    """
    samtools view -c -F 0xF04 ${aligned_bam} > aligned_count.txt
    samtools view -c -F 0xF04 ${final_bam} > final_count.txt
    cat > settings.json <<'SETTINGS'
    ${groovy.json.JsonOutput.toJson(settings)}
    SETTINGS
    HAS_CALLED=\$(python3 ${helper} prepare --sample ${meta.id} --consensus ${consensus} \\
        --raw-stats ${raw_stats} --trim-stats ${trim_stats} --coverage ${coverage} --fai ${fai} \\
        --variants ${vcf} --aligned-count aligned_count.txt --final-count final_count.txt \\
        --settings settings.json ${optional})
    """
}
