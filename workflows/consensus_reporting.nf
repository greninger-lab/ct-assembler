include { DATABASE_PROVENANCE } from '../modules/local/database_provenance'
include { REPORT_INPUTS } from '../modules/local/report_inputs'
include { BAKTA_ANNOTATE } from '../modules/local/bakta_annotate'
include { ANNOTATION_ALIGN } from '../modules/local/annotation_align'
include { SPLIT_ANNOTATIONS } from '../modules/local/split_annotations'
include { ANNOTATION_INDEX } from '../modules/local/annotation_index'
include { CONSENSUS_MLST } from '../modules/local/consensus_typing'
include { PREPARE_CT_TYPING_PANEL; CT_REFERENCE_SKETCH; CT_MASH; CT_FASTANI } from '../modules/local/ct_reference_typing'
include { MIXED_ALLELES } from '../modules/local/mixed_alleles'
include { CONSENSUS_REPORTS } from '../modules/local/consensus_reports'
include { REFERENCE_VARIANT_METRICS } from '../modules/local/reference_variant_metrics'
include { ROBUST_OMPA_TYPING } from './ompa_typing'
include { PLASMID_MLST } from '../modules/local/plasmid_mlst'

workflow CONSENSUS_REPORTING {
    take:
    inputs
    reference
    common_bams
    common_coverage
    trimmed_reads
    samples
    assembly_metadata
    gap_metadata
    confidence_metadata
    preprocessing_metadata
    orientation_metadata
    read_filter_metadata
    resources
    plasmid_bams

    main:
    helper = file("${projectDir}/bin/consensus_reports.py", checkIfExists: true)
    settings = [
        pipeline_version: workflow.manifest.version,
        host_removal_enabled: !params.skip_host_removal,
        taxon_extraction_enabled: !params.skip_taxon_extraction,
        assembly_method: params.assembly_method,
        denovo_assembler: params.denovo_assembler,
        consensus_confidence_enabled: params.consensus_confidence_enabled,
        gap_filling_enabled: params.gap_filling_enabled && params.assembly_method == 'hybrid',
        assembly_read_correction: params.assembly_read_correction,
        assembly_read_merging: params.assembly_read_merging,
        orient_consensus: params.orient_consensus,
        variant_caller: params.variant_caller,
        variant_reference: params.fasta.toString(),
        annotation_enabled: params.annotation_enabled,
        annotation_min_coverage: params.annotation_min_coverage as double,
        min_final_called_fraction: params.min_final_called_fraction as double,
        mlst_enabled: resources.mlst_enabled,
        ompa_typing_enabled: params.ompa_typing_enabled,
        plasmid_mlst_enabled: params.plasmid_mlst_enabled && !params.skip_plasmid_detection,
        ct_typing_enabled: params.ct_typing_enabled,
        ct_typing_min_called_fraction: params.ct_typing_min_called_fraction as double,
        mixed_detection_enabled: params.mixed_detection_enabled,
        mixed_min_af: params.mixed_min_af as double,
        mixed_max_af: params.mixed_max_af as double,
        mixed_min_depth: params.mixed_min_depth as int,
        mixed_min_strand_reads: params.mixed_min_strand_reads as int,
        mixed_het_threshold: params.mixed_het_threshold as int
    ]
    DATABASE_PROVENANCE(params.annotation_enabled ? resources.bakta_db.toString() : '',
        resources.mlst_enabled ? resources.mlst_db.toString() : '',
        params.plasmid_mlst_enabled && !params.skip_plasmid_detection ? resources.plasmid_mlst_db.toString() : '',
        file("${projectDir}/bin/database_provenance.py",checkIfExists:true))
    REPORT_INPUTS(inputs, helper, settings)
    REFERENCE_VARIANT_METRICS(common_bams.join(common_coverage), helper)
    records = REPORT_INPUTS.out.metrics.map { meta, f -> [meta.id, 'metrics', f] }
        .mix(assembly_metadata.map { meta, f -> [meta.id, 'assembly', f] })
        .mix(REFERENCE_VARIANT_METRICS.out.metrics.map { meta, f -> [meta.id, 'variant_metrics', f] })
        .mix(gap_metadata.map { meta, f -> [meta.id, 'gapfill', f] })
        .mix(confidence_metadata.map { meta, f -> [meta.id, 'consensus_confidence', f] })
        .mix(preprocessing_metadata.map { meta, f -> [meta.id, 'assembly_preprocessing', f] })
        .mix(read_filter_metadata.map { meta, f -> [meta.id, 'read_filter', f] })
        .mix(orientation_metadata.map { meta, f -> [meta.id, 'orientation', f] })
    if (params.plasmid_mlst_enabled && !params.skip_plasmid_detection) {
        plasmid_typing = inputs.filter { row -> row[10] && row[11] }
            .map { row -> [row[0], row[11], row[10]] }
        PLASMID_MLST(plasmid_typing, resources.plasmid_mlst_db.toString(),
            file("${projectDir}/bin/plasmid_mlst.py",checkIfExists:true))
        records = records.mix(PLASMID_MLST.out.metrics.map { meta, f -> [meta.id,'plasmid_mlst',f] })
    }
    if (params.ompa_typing_enabled) {
        ROBUST_OMPA_TYPING(inputs.map { row -> [row[0],row[1]] },trimmed_reads,
                           file(params.ompa_db,checkIfExists:true))
        records=records.mix(ROBUST_OMPA_TYPING.out.metrics.map { meta, f -> [meta.id,'ompa_robust',f] })
    }
    if (params.annotation_enabled) {
        BAKTA_ANNOTATE(REPORT_INPUTS.out.annotation, resources.bakta_db.toString())
        annotation_input = inputs.map { row -> [row[0],row[5]] }
            .join(plasmid_bams,remainder:true)
            .map { meta, chromosome_bam, plasmid_files -> [meta,chromosome_bam,plasmid_files ?: []] }
            .join(BAKTA_ANNOTATE.out.fna)
        ANNOTATION_ALIGN(annotation_input,file("${projectDir}/bin/annotation_mapping.py",checkIfExists:true))
        ANNOTATION_INDEX(ANNOTATION_ALIGN.out.bam)
        SPLIT_ANNOTATIONS(BAKTA_ANNOTATE.out.fna.join(BAKTA_ANNOTATE.out.gff)
            .join(BAKTA_ANNOTATE.out.gbff).join(ANNOTATION_INDEX.out.bam),
            file("${projectDir}/bin/split_annotations.py", checkIfExists: true))
        records = records.mix(BAKTA_ANNOTATE.out.json.map { meta, f -> [meta.id, 'annotation', f] })
            .mix(ANNOTATION_INDEX.out.bam.map { meta, bam, bai -> [meta.id, 'annotation_bam', bai] })
    }
    if (resources.mlst_enabled) {
        called = REPORT_INPUTS.out.called.filter { meta, has_called -> has_called == 'true' }.map { meta, has_called -> [meta] }
        typing_input = inputs.map { it -> [it[0], it[1]] }.join(called)
        CONSENSUS_MLST(typing_input, resources.mlst_db.toString(),file("${projectDir}/bin/chromosome_mlst.py",checkIfExists:true))
        records = records.mix(CONSENSUS_MLST.out.metrics.map { meta, f -> [meta.id, 'chromosome_mlst', f] })
    }
    if (params.ct_typing_enabled) {
        PREPARE_CT_TYPING_PANEL(file(params.chromosome_panel,checkIfExists:true),
                                file("${projectDir}/bin/hybrid_reference.py",checkIfExists:true))
        CT_REFERENCE_SKETCH(PREPARE_CT_TYPING_PANEL.out.references)
        CT_MASH(REPORT_INPUTS.out.genome_typing, CT_REFERENCE_SKETCH.out.sketch)
        CT_FASTANI(REPORT_INPUTS.out.genome_typing, PREPARE_CT_TYPING_PANEL.out.references)
        records = records.mix(CT_MASH.out.distances.map { meta, f -> [meta.id, 'mash', f] })
            .mix(CT_FASTANI.out.ani.map { meta, f -> [meta.id, 'ani', f] })
    }
    if (params.mixed_detection_enabled) {
        MIXED_ALLELES(common_bams, reference)
        records = records.mix(MIXED_ALLELES.out.alleles.map { meta, f -> [meta.id, 'mixed', f] })
    }
    bundle = records.collect(flat: false).map { items ->
        [items.collect { [sample: it[0], kind: it[1]] }, items.collect { it[2] }]
    }
    CONSENSUS_REPORTS(samples, bundle, helper, settings)

    emit:
    summary = CONSENSUS_REPORTS.out.summary
    summary_tsv = CONSENSUS_REPORTS.out.summary_tsv
    final_summary = CONSENSUS_REPORTS.out.final_summary
    reports = CONSENSUS_REPORTS.out.per_sample
}
