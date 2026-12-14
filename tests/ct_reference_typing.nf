nextflow.enable.dsl=2
include { PREPARE_CT_TYPING_PANEL; CT_REFERENCE_SKETCH; CT_MASH; CT_FASTANI } from '../modules/local/ct_reference_typing'

workflow {
    PREPARE_CT_TYPING_PANEL(file(params.panel,checkIfExists:true),file("${projectDir}/../bin/hybrid_reference.py"))
    CT_REFERENCE_SKETCH(PREPARE_CT_TYPING_PANEL.out.references)
    query=Channel.of([[id:'query'],file(params.query,checkIfExists:true)])
    CT_MASH(query,CT_REFERENCE_SKETCH.out.sketch)
    CT_FASTANI(query,PREPARE_CT_TYPING_PANEL.out.references)
}
