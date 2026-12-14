include { MAKE_GAP_TILES; ALIGN_GAP_TILES; ALIGN_REFERENCE_REPEATS; REFINE_CONSENSUS_MASK } from '../modules/local/gap_filling'
include { CONSENSUS_CONFIDENCE_MASK } from '../modules/local/consensus_confidence'
include { BCFTOOLS_CONSENSUS } from '../modules/nf-core/bcftools/consensus/main'
workflow {
    cases=Channel.fromPath(params.repeat_rescue_inputs,checkIfExists:true).splitCsv(header:true).map { row ->
        def meta=[id:row.sample,single_end:false]
        def paths=['bam','bai','fasta','fai','dict','vcf','tbi','mask','low_depth','rejected','contigs','gvcf','gtbi']
            .collect { key -> file(row[key],checkIfExists:true) }
        [meta]+paths
    }
    helper=file("${projectDir}/../bin/gap_fill.py",checkIfExists:true)
    base=cases.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,low,rejected,contigs,gvcf,gtbi ->
        [meta,bam,bai,fa,fai,dict,vcf,tbi,mask,low,rejected] }
    references=cases.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,low,rejected,contigs,gvcf,gtbi -> [meta,fa] }
    MAKE_GAP_TILES(cases.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,low,rejected,contigs,gvcf,gtbi -> [meta,contigs] },helper)
    ALIGN_GAP_TILES(MAKE_GAP_TILES.out.tiles.join(references))
    repeats=references.map { meta,fa -> [meta,[]] }
    if (params.gap_fill_reference_repeats) {
        ALIGN_REFERENCE_REPEATS(references)
        repeats=ALIGN_REFERENCE_REPEATS.out.alignments
    }
    REFINE_CONSENSUS_MASK(base.join(MAKE_GAP_TILES.out.tiles).join(ALIGN_GAP_TILES.out.alignments).join(repeats),helper)
    confidence_data=cases.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,low,rejected,contigs,gvcf,gtbi -> [meta,fai,bam,bai,gvcf,gtbi] }
    CONSENSUS_CONFIDENCE_MASK(REFINE_CONSENSUS_MASK.out.consensus_input.join(confidence_data)
        .join(REFINE_CONSENSUS_MASK.out.filled)
        .map { meta,vcf,tbi,fa,mask,fai,bam,bai,gvcf,gtbi,rescue -> [meta,vcf,tbi,fa,fai,bam,bai,gvcf,gtbi,mask,rescue] },
        file("${projectDir}/../bin/consensus_confidence.py",checkIfExists:true))
    BCFTOOLS_CONSENSUS(CONSENSUS_CONFIDENCE_MASK.out.consensus_input)
}
