nextflow.enable.dsl = 2
include { PREPARE_CHROMOSOME_PANEL; SELECT_CHROMOSOME } from '../modules/local/hybrid_assembly'
include { PREPARE_REFERENCE } from '../modules/local/prepare_reference'

workflow {
    helper = file("${projectDir}/../bin/hybrid_reference.py",checkIfExists:true)
    PREPARE_CHROMOSOME_PANEL(file(params.chromosome_panel,checkIfExists:true),helper)
    PREPARE_REFERENCE(file(params.fasta,checkIfExists:true))
    distances = Channel.fromPath(params.selection_distances,checkIfExists:true)
        .map { path -> [[id:path.baseName.replace('.distances',''),single_end:false],path] }
    SELECT_CHROMOSOME(distances,PREPARE_CHROMOSOME_PANEL.out.panel,PREPARE_REFERENCE.out.reference,helper)
}
