include { PLASMID_MAPPING as LINEAR_PLASMID } from './plasmid_mapping'
include { PLASMID_MAPPING as ROTATED_PLASMID } from './plasmid_mapping'
include { ALIGN_PLASMID_CANDIDATES; CIRCULAR_PLASMID_REPORT } from '../modules/local/plasmid_circular'

workflow PLASMID_ASSEMBLY {
    take:
    reads
    references
    rotated_references
    candidate_targets
    panel
    main:
    LINEAR_PLASMID(reads, references)
    ROTATED_PLASMID(reads, rotated_references)
    ALIGN_PLASMID_CANDIDATES(candidate_targets, panel)
    combined = LINEAR_PLASMID.out.evidence.join(ROTATED_PLASMID.out.evidence)
        .join(references).join(ALIGN_PLASMID_CANDIDATES.out.alignment)
        .map { meta, bam, bai, vcf, mask, r_bam, r_bai, r_vcf, r_mask, fa, fai, dict, bed, selection, scores, paf ->
            [meta, bam, bai, vcf, mask, r_bam, r_bai, r_vcf, r_mask, fa, selection, paf] }
    CIRCULAR_PLASMID_REPORT(combined, panel,
        file("${projectDir}/bin/plasmid_circular.py"), file("${projectDir}/bin/plasmids.py"))
    annotation_bam_records = LINEAR_PLASMID.out.evidence.join(ROTATED_PLASMID.out.evidence)
        .map { meta, bam, bai, vcf, mask, rotated_bam, rotated_bai, rotated_vcf, rotated_mask -> [meta,[bam,rotated_bam]] }
    emit:
    consensus = CIRCULAR_PLASMID_REPORT.out.consensus
    detection = CIRCULAR_PLASMID_REPORT.out.report
    annotation_bams = annotation_bam_records
}
