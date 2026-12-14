include { BOWTIE2_BUILD } from '../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN } from '../modules/nf-core/bowtie2/align/main'
include { PICARD_MARKDUPLICATES } from '../modules/nf-core/picard/markduplicates/main'
include { SUBSAMPLE } from '../modules/local/subsample'
include { CALL_HAPLOID_GATK; CALL_HAPLOID_PARABRICKS } from '../modules/local/haploid_callers'
include { COVERAGE_MASK } from '../modules/local/coverage_mask'
include { FILTER_VARIANTS } from '../modules/local/filter_variants'
include { BCFTOOLS_CONSENSUS } from '../modules/nf-core/bcftools/consensus/main'
include { CALL_REFERENCE_CONFIDENCE; CONSENSUS_CONFIDENCE_MASK; RESOLVE_ACCEPTED_DELETIONS; MERGE_CONSENSUS_QC } from '../modules/local/consensus_confidence'
include { MAKE_GAP_TILES; ALIGN_GAP_TILES; ALIGN_REFERENCE_REPEATS; REFINE_CONSENSUS_MASK } from '../modules/local/gap_filling'

include { PREPARE_CIRCULAR_RECOVERY; ALIGN_CIRCULAR_RECOVERY; CALL_CIRCULAR_CONFIDENCE; VALIDATE_CIRCULAR_RECOVERY } from '../modules/local/circular_recovery'

workflow READ_CONSENSUS {
    take:
    reads
    references // [meta, fasta, fai, dict], joined by sample, never paired by task-completion order.
    caller
    make_consensus
    contigs
    gap_helper
    main:
    BOWTIE2_BUILD(references.map { meta, fa, fai, dict -> [meta, fa] })
    mapping = reads.join(BOWTIE2_BUILD.out.index)
    BOWTIE2_ALIGN(mapping.map { meta, reads, index -> [meta, reads] },
                  mapping.map { meta, reads, index -> [meta, index] }, [[:], []], false, true)
    if (params.skip_dedup) {
        bam = BOWTIE2_ALIGN.out.bam
    } else {
        PICARD_MARKDUPLICATES(BOWTIE2_ALIGN.out.bam, [[:], []], [[:], []])
        bam = PICARD_MARKDUPLICATES.out.bam
    }
    SUBSAMPLE(bam, params.max_reads, params.subsample_seed)
    calling = SUBSAMPLE.out.bam.join(references)
    if (caller == 'parabricks') {
        CALL_HAPLOID_PARABRICKS(calling.map { meta, bam, bai, fa, fai, dict -> [meta, bam, bai, fa, fai, dict, []] })
        raw = CALL_HAPLOID_PARABRICKS.out.vcf
    } else {
        CALL_HAPLOID_GATK(calling.map { meta, bam, bai, fa, fai, dict -> [meta, bam, bai, fa, fai, dict, []] })
        raw = CALL_HAPLOID_GATK.out.vcf
    }
    COVERAGE_MASK(calling)
    FILTER_VARIANTS(raw.join(COVERAGE_MASK.out.mask).join(references)
        .map { meta, vcf, mask, fa, fai, dict -> [meta, vcf, [], mask, fa, fai, dict] })
    consensus = Channel.empty()
    gap_metadata = Channel.empty()
    confidence_metadata = Channel.empty()
    if (make_consensus) {
        confidence_helper=file("${moduleDir}/../bin/consensus_confidence.py",checkIfExists:true)
        deletion_metadata=references.map { meta,fa,fai,dict -> [meta,[]] }
        circular_metadata=references.map { meta,fa,fai,dict -> [meta,[]] }
        confidence_rejections=references.map { meta,fa,fai,dict -> [meta,[]] }
        circular_rescued=references.map { meta,fa,fai,dict -> [meta,[]] }
        consensus_input = FILTER_VARIANTS.out.variants.join(references)
            .map { meta, vcf, tbi, mask, fa, fai, dict -> [meta, vcf, tbi, fa, mask] }
        rescued = references.map { meta,fa,fai,dict -> [meta,[]] }
        if (params.gap_filling_enabled && params.assembly_method == 'hybrid') {
            helper = gap_helper
            MAKE_GAP_TILES(contigs, helper)
            ALIGN_GAP_TILES(MAKE_GAP_TILES.out.tiles.join(references)
                .map { meta, tiles, fa, fai, dict -> [meta, tiles, fa] })
            repeat_alignments = references.map { meta, fa, fai, dict -> [meta, []] }
            if (params.gap_fill_reference_repeats) {
                ALIGN_REFERENCE_REPEATS(references.map { meta, fa, fai, dict -> [meta, fa] })
                repeat_alignments = ALIGN_REFERENCE_REPEATS.out.alignments
            }
            REFINE_CONSENSUS_MASK(calling.join(FILTER_VARIANTS.out.variants)
                .join(COVERAGE_MASK.out.mask).join(FILTER_VARIANTS.out.rejected)
                .join(MAKE_GAP_TILES.out.tiles).join(ALIGN_GAP_TILES.out.alignments)
                .join(repeat_alignments), helper)
            consensus_input = REFINE_CONSENSUS_MASK.out.consensus_input
            gap_metadata = REFINE_CONSENSUS_MASK.out.metadata
            rescued = REFINE_CONSENSUS_MASK.out.filled
        }
        if (params.consensus_resolve_deletions) {
            RESOLVE_ACCEPTED_DELETIONS(consensus_input.join(COVERAGE_MASK.out.mask).join(FILTER_VARIANTS.out.rejected),confidence_helper)
            consensus_input=RESOLVE_ACCEPTED_DELETIONS.out.consensus_input
            deletion_metadata=RESOLVE_ACCEPTED_DELETIONS.out.metadata
        }
        preconfidence_mask=consensus_input.map { meta,vcf,tbi,fa,mask -> [meta,mask] }
        confidence_metadata=references.map { meta,fa,fai,dict -> [meta,[]] }
        if (params.consensus_confidence_enabled) {
            CALL_REFERENCE_CONFIDENCE(calling)
            CONSENSUS_CONFIDENCE_MASK(consensus_input.join(calling)
                .join(CALL_REFERENCE_CONFIDENCE.out.gvcf).join(rescued)
                .map { meta,vcf,tbi,fa,mask,bam,bai,fa2,fai,dict,gvcf,gtbi,rescue ->
                    [meta,vcf,tbi,fa,fai,bam,bai,gvcf,gtbi,mask,rescue] },confidence_helper)
            consensus_input = CONSENSUS_CONFIDENCE_MASK.out.consensus_input
            confidence_metadata = CONSENSUS_CONFIDENCE_MASK.out.metrics
            confidence_rejections=CONSENSUS_CONFIDENCE_MASK.out.rejections
        }
        if (params.consensus_circular_recovery && params.consensus_confidence_enabled && params.assembly_method=='hybrid') {
            circular_helper=file("${moduleDir}/../bin/circular_recovery.py",checkIfExists:true)
            circular_input=consensus_input.join(calling).join(preconfidence_mask)
                .join(FILTER_VARIANTS.out.rejected).join(CALL_REFERENCE_CONFIDENCE.out.gvcf).join(reads)
                .map { meta,vcf,tbi,fa,mask,bam,bai,fa2,fai,dict,pre_mask,rejected,gvcf,gtbi,read_files ->
                    [meta,bam,bai,fa,vcf,mask,pre_mask,rejected,gvcf,read_files] }
            PREPARE_CIRCULAR_RECOVERY(circular_input,circular_helper,confidence_helper)
            ALIGN_CIRCULAR_RECOVERY(PREPARE_CIRCULAR_RECOVERY.out.prepared,circular_helper,confidence_helper)
            CALL_CIRCULAR_CONFIDENCE(ALIGN_CIRCULAR_RECOVERY.out.bam.join(PREPARE_CIRCULAR_RECOVERY.out.prepared
                .map { meta,fa,fai,dict,r1,r2,single,sites,info -> [meta,fa,fai,dict,sites] }),circular_helper,confidence_helper)
            VALIDATE_CIRCULAR_RECOVERY(PREPARE_CIRCULAR_RECOVERY.out.prepared.join(ALIGN_CIRCULAR_RECOVERY.out.bam)
                .join(CALL_CIRCULAR_CONFIDENCE.out.gvcf).join(consensus_input)
                .map { meta,rotated,fai,dict,r1,r2,single,sites,info,bam,bai,gvcf,vcf,tbi,fa,mask ->
                    [meta,vcf,tbi,fa,mask,rotated,sites,info,bam,bai,gvcf] },circular_helper,confidence_helper)
            consensus_input=VALIDATE_CIRCULAR_RECOVERY.out.consensus_input
            circular_metadata=VALIDATE_CIRCULAR_RECOVERY.out.metadata
            circular_rescued=VALIDATE_CIRCULAR_RECOVERY.out.rescued
        }
        MERGE_CONSENSUS_QC(confidence_metadata.join(deletion_metadata).join(circular_metadata).join(confidence_rejections).join(circular_rescued),confidence_helper)
        confidence_metadata=MERGE_CONSENSUS_QC.out.metrics
        BCFTOOLS_CONSENSUS(consensus_input)
        consensus = BCFTOOLS_CONSENSUS.out.fasta
    }
    emit:
    fasta = consensus
    variants = FILTER_VARIANTS.out.variants
    final_bam = SUBSAMPLE.out.bam
    aligned_bam = BOWTIE2_ALIGN.out.bam
    coverage = COVERAGE_MASK.out.coverage
    gapfill = gap_metadata
    confidence = confidence_metadata
}
