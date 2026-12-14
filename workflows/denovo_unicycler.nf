include { UNICYCLER } from '../modules/nf-core/unicycler/main'
include { FINALIZE_SPADES_CONTIGS as FINALIZE_UNICYCLER_CONTIGS } from '../modules/local/spades_input'

workflow DENOVO_UNICYCLER {
    take:
    reads
    helper
    main:
    prepared = reads.map { meta, files, layout ->
        def paths = files instanceof List ? files : [files]
        def expected = layout in ['single','raw_single','merged_only'] ? 1 : layout == 'paired_merged' ? 3 : layout in ['paired','raw_paired'] ? 2 : 0
        if (!expected || paths.size() != expected) error "Invalid Unicycler read layout: ${layout}"
        if (!layout.startsWith('raw_')) {
            def first=paths.find { it.name=='assembly_1.fastq.gz' }
            def second=paths.find { it.name=='assembly_2.fastq.gz' }
            def merged=paths.find { it.name=='assembly_merged.fastq.gz' }
            paths=layout=='merged_only' ? [merged] : layout=='single' ? [first] : layout=='paired_merged' ? [first,second,merged] : [first,second]
            if (paths.any { it==null }) error "Missing Unicycler input for layout: ${layout}"
        }
        [meta,paths,[]]
    }
    UNICYCLER(prepared)
    FINALIZE_UNICYCLER_CONTIGS(UNICYCLER.out.scaffolds.map { meta, contigs -> [meta, contigs, []] },helper)
    emit:
    contigs = FINALIZE_UNICYCLER_CONTIGS.out.contigs
    assembler_log = UNICYCLER.out.log
    graph = UNICYCLER.out.gfa
    versions = UNICYCLER.out.versions_unicycler
    spades_versions = UNICYCLER.out.versions_spades
}
