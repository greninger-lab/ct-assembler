include { SPADES } from '../modules/nf-core/spades/main'
include { PREPARE_SPADES_DATASET; FINALIZE_SPADES_CONTIGS } from '../modules/local/spades_input'

workflow DENOVO_SPADES {
    take:
    reads
    helper
    main:
    PREPARE_SPADES_DATASET(reads)
    SPADES(PREPARE_SPADES_DATASET.out.dataset.map { meta, reads, dataset -> [meta, reads, [], []] },
           PREPARE_SPADES_DATASET.out.dataset.map { meta, reads, dataset -> dataset }, [])
    FINALIZE_SPADES_CONTIGS(SPADES.out.contigs.join(SPADES.out.assembly_status), helper)
    emit:
    contigs = FINALIZE_SPADES_CONTIGS.out.contigs
    assembler_log = SPADES.out.log
    versions = SPADES.out.versions_spades
    assembly_status = SPADES.out.assembly_status
}
