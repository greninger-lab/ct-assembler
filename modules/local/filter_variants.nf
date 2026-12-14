process FILTER_VARIANTS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/bcftools:1.20--h8b25389_0'

    input:
    tuple val(meta), path(vcf), path(tbi), path(low_depth_mask), path(fasta), path(fai), path(dict)

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), path("${meta.id}.consensus_mask.bed"), emit: variants
    tuple val(meta), path("${meta.id}.rejected_variants.bed"), emit: rejected
    path 'versions.yml', emit: versions

    script:
    def passing = "QUAL>=${params.min_variant_quality} && FMT/DP>=${params.min_depth} && FMT/AD[0:1]/FMT/DP>=${params.variant_af} && GT=\"alt\""
    """
    bcftools norm -f ${fasta} -m -any ${vcf} -Oz -o normalized.vcf.gz
    bcftools view -i '${passing}' normalized.vcf.gz -Oz -o ${meta.id}.filtered.vcf.gz
    bcftools index --tbi ${meta.id}.filtered.vcf.gz
    # Rejected variants become N, rather than silently reverting to the reference.
    bcftools view -e '${passing}' normalized.vcf.gz \\
        | bcftools query -f '%CHROM\\t%POS0\\t%END\\n' > ${meta.id}.rejected_variants.bed
    cat ${low_depth_mask} ${meta.id}.rejected_variants.bed > ${meta.id}.consensus_mask.bed
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -n1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
