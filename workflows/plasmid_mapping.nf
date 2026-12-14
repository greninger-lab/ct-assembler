include { BOWTIE2_BUILD as PLASMID_SELECTED_BUILD } from '../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN as PLASMID_SELECTED_ALIGN } from '../modules/nf-core/bowtie2/align/main'
include { PICARD_MARKDUPLICATES as PLASMID_DEDUP } from '../modules/nf-core/picard/markduplicates/main'
include { SUBSAMPLE as PLASMID_FINAL_BAM } from '../modules/local/subsample'
include { GATK4_HAPLOTYPECALLER as PLASMID_HAPLOTYPECALLER } from '../modules/nf-core/gatk4/haplotypecaller/main'
include { COVERAGE_MASK as PLASMID_COVERAGE_MASK } from '../modules/local/coverage_mask'
include { FILTER_VARIANTS as PLASMID_FILTER_VARIANTS } from '../modules/local/filter_variants'
include { EXTRACT_PLASMID_BAM } from '../modules/local/extract_plasmid_bam'

workflow PLASMID_MAPPING {
    take:
    reads
    references // [meta, fasta, fai, dict, selected BED, selection JSON, panel scores]

    main:
    PLASMID_SELECTED_BUILD(references.map { meta, fa, fai, dict, bed, selection, scores -> [meta, fa] })
    aligned_input = reads.join(PLASMID_SELECTED_BUILD.out.index)
    PLASMID_SELECTED_ALIGN(
        aligned_input.map { meta, reads, index -> [meta, reads] },
        aligned_input.map { meta, reads, index -> [meta, index] },
        [[:], []], false, true
    )
    EXTRACT_PLASMID_BAM(
        PLASMID_SELECTED_ALIGN.out.bam.join(references)
            .map { meta, bam, fa, fai, dict, bed, selection, scores -> [meta, bam, bed] }
    )
    if (params.skip_dedup) {
        bam = EXTRACT_PLASMID_BAM.out.bam
    } else {
        PLASMID_DEDUP(EXTRACT_PLASMID_BAM.out.bam, [[:], []], [[:], []])
        bam = PLASMID_DEDUP.out.bam
    }
    // Plasmid evidence is not reduced by the chromosome subsampling cap.
    PLASMID_FINAL_BAM(bam, 0, params.subsample_seed)
    calling_input = PLASMID_FINAL_BAM.out.bam.join(references)
    PLASMID_HAPLOTYPECALLER(
        calling_input.map { meta, bam, bai, fa, fai, dict, bed, selection, scores -> [meta, [bam], [bai], bed, []] },
        calling_input.map { meta, bam, bai, fa, fai, dict, bed, selection, scores -> [meta, fa] },
        calling_input.map { meta, bam, bai, fa, fai, dict, bed, selection, scores -> [meta, fai] },
        calling_input.map { meta, bam, bai, fa, fai, dict, bed, selection, scores -> [meta, dict] },
        [[:], []], [[:], []]
    )
    PLASMID_COVERAGE_MASK(calling_input.map { meta, bam, bai, fa, fai, dict, bed, selection, scores -> [meta, bam, bai, fa, fai, dict] })
    filtering_input = PLASMID_HAPLOTYPECALLER.out.vcf.join(PLASMID_HAPLOTYPECALLER.out.tbi)
        .join(PLASMID_COVERAGE_MASK.out.mask).join(references)
    PLASMID_FILTER_VARIANTS(filtering_input.map { meta, vcf, tbi, mask, fa, fai, dict, bed, selection, scores -> [meta, vcf, tbi, mask, fa, fai, dict] })
    emit:
    evidence = PLASMID_FINAL_BAM.out.bam.join(PLASMID_FILTER_VARIANTS.out.variants)
        .map { meta, bam, bai, vcf, tbi, mask -> [meta, bam, bai, vcf, mask] }
}
