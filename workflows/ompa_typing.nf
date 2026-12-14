include { OMPA_LOCATE; OMPA_PILEUP; EMPTY_OMPA_PILEUP; OMPA_FINALIZE } from '../modules/local/ompa_typing'
include { BOWTIE2_BUILD as OMPA_READ_BUILD } from '../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN as OMPA_READ_ALIGN } from '../modules/nf-core/bowtie2/align/main'
include { PICARD_MARKDUPLICATES as OMPA_READ_DEDUP } from '../modules/nf-core/picard/markduplicates/main'

workflow ROBUST_OMPA_TYPING {
    take:
    consensus
    reads
    database
    main:
    helper=file("${moduleDir}/../bin/ompa_typing.py",checkIfExists:true)
    OMPA_LOCATE(consensus,database,helper)
    located=OMPA_LOCATE.out.prepared.filter { meta, fa, location, bed, has_locus -> has_locus=='true' }
        .map { meta, fa, location, bed, has_locus -> [meta,fa,location,bed] }
    OMPA_READ_BUILD(located.map { meta, fa, location, bed -> [meta,fa] })
    align_input=reads.join(OMPA_READ_BUILD.out.index)
    OMPA_READ_ALIGN(align_input.map { meta, reads, index -> [meta,reads] },
                    align_input.map { meta, reads, index -> [meta,index] }, [[:],[]],false,true)
    bam=OMPA_READ_ALIGN.out.bam
    if (!params.skip_dedup) {
        OMPA_READ_DEDUP(bam,[[:],[]],[[:],[]])
        bam=OMPA_READ_DEDUP.out.bam
    }
    OMPA_PILEUP(bam.join(located))
    EMPTY_OMPA_PILEUP(OMPA_LOCATE.out.prepared.filter { meta, fa, location, bed, has_locus -> has_locus=='false' }
        .map { meta, fa, location, bed, has_locus -> meta })
    pileups=OMPA_PILEUP.out.pileup.mix(EMPTY_OMPA_PILEUP.out.pileup)
    OMPA_FINALIZE(OMPA_LOCATE.out.prepared.map { meta, fa, location, bed, has_locus -> [meta,location] }.join(pileups),helper)
    emit:
    metrics=OMPA_FINALIZE.out.metrics
    summary=OMPA_FINALIZE.out.summary
}
