process MIXED_ALLELES {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/bcftools:1.20--h8b25389_0'
    input:
    tuple val(meta), path(bam), path(bai)
    tuple path(fasta), path(fai), path(dict)
    output:
    tuple val(meta), path("${meta.id}.mixed.raw.tsv"), emit: alleles
    script:
    """
    bcftools mpileup -f ${fasta} -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR,FORMAT/DP \\
        -Q ${params.min_base_quality} -q ${params.min_mapping_quality} -d 1000 -Ou ${bam} \\
        | bcftools call -mv --ploidy 2 -Ou \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT[\\t%DP\\t%AD\\t%ADF\\t%ADR]\\n' > ${meta.id}.mixed.raw.tsv
    """
}
