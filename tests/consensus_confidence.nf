nextflow.enable.dsl=2
include { CALL_REFERENCE_CONFIDENCE; CONSENSUS_CONFIDENCE_MASK } from '../modules/local/consensus_confidence'
include { BCFTOOLS_CONSENSUS } from '../modules/nf-core/bcftools/consensus/main'

workflow {
    ready=Channel.fromPath(params.confidence_inputs,checkIfExists:true).splitCsv(header:true).map { row ->
        def meta=[id:row.id,single_end:false]
        [meta,file(row.bam,checkIfExists:true),file(row.bai,checkIfExists:true),file(row.fasta,checkIfExists:true),
            file(row.fai,checkIfExists:true),file(row.dict,checkIfExists:true),file(row.variants,checkIfExists:true),
            file(row.tbi,checkIfExists:true),file(row.mask,checkIfExists:true),file(row.rescued,checkIfExists:true),
            file(row.gvcf,checkIfExists:true),file(row.gtbi,checkIfExists:true)]
    }
    if (params.regenerate_confidence) {
        CALL_REFERENCE_CONFIDENCE(ready.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,rescued,gvcf,gtbi -> [meta,bam,bai,fa,fai,dict] })
        gvcfs=CALL_REFERENCE_CONFIDENCE.out.gvcf
    } else {
        gvcfs=ready.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,rescued,gvcf,gtbi -> [meta,gvcf,gtbi] }
    }
    CONSENSUS_CONFIDENCE_MASK(ready.map { meta,bam,bai,fa,fai,dict,vcf,tbi,mask,rescued,gvcf,gtbi ->
        [meta,vcf,tbi,fa,fai,bam,bai,mask,rescued] }.join(gvcfs)
        .map { meta,vcf,tbi,fa,fai,bam,bai,mask,rescued,gvcf,gtbi -> [meta,vcf,tbi,fa,fai,bam,bai,gvcf,gtbi,mask,rescued] },
        file("${projectDir}/../bin/consensus_confidence.py",checkIfExists:true))
    BCFTOOLS_CONSENSUS(CONSENSUS_CONFIDENCE_MASK.out.consensus_input)
}
