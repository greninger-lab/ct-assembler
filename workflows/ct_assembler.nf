include { KRAKEN2_KRAKEN2; KRAKEN2_KRAKEN2 as KRAKEN2_REMOVE_HUMAN } from '../modules/nf-core/kraken2/kraken2/main'
include { KRAKEN2_EXTRACT } from '../modules/local/kraken2_extract'
include { READ_FILTER_COUNTS; EMPTY_ASSEMBLY_CONTIGS; EMPTY_REFERENCE_DISTANCES } from '../modules/local/read_filter_counts'
include { TRIMMOMATIC } from '../modules/nf-core/trimmomatic/main'
include { PREPARE_REFERENCE } from '../modules/local/prepare_reference'
include { PREPARE_REFERENCE as PREPARE_PLASMID_PANEL } from '../modules/local/prepare_reference'
include { BOWTIE2_BUILD as PLASMID_PANEL_BUILD } from '../modules/nf-core/bowtie2/build/main'
include { BOWTIE2_ALIGN as PLASMID_PANEL_ALIGN } from '../modules/nf-core/bowtie2/align/main'
include { SELECT_PLASMID_REFERENCE } from '../modules/local/select_plasmid_reference'
include { PLASMID_ASSEMBLY } from './plasmid_assembly'
include { SEQKIT_STATS as SEQKIT_RAW } from '../modules/nf-core/seqkit/stats/main'
include { SEQKIT_STATS as SEQKIT_TRIMMED } from '../modules/nf-core/seqkit/stats/main'
include { PREPARE_CHROMOSOME_PANEL; SKETCH_CHROMOSOME_PANEL; MATCH_CHROMOSOME_READS;
          SELECT_CHROMOSOME; ALIGN_CONTIGS; BUILD_HYBRID_REFERENCE;
          PREPARE_BRIDGE_TILES; ALIGN_BRIDGE_TILES; PROPOSE_DIVERGENT_CONTIGS;
          ALIGN_DIVERGENT_BRIDGES; VALIDATE_DIVERGENT_CONTIGS } from '../modules/local/hybrid_assembly'
include { DENOVO_UNICYCLER } from './denovo_unicycler'
include { DENOVO_SPADES } from './denovo_spades'
include { APPLY_DENOVO_STATUS } from '../modules/local/spades_input'
include { READ_CONSENSUS as ASSEMBLY_MAPPING } from './read_consensus'
include { READ_CONSENSUS as COMMON_MAPPING } from './read_consensus'
include { CONSENSUS_REPORTING } from './consensus_reporting'
include { PREPROCESS_ASSEMBLY_READS } from '../modules/local/assembly_preprocess'
include { PREPARE_ORIENTATION; ALIGN_ORIENTATION; ORIENT_CONSENSUS } from '../modules/local/orient_consensus'
include { PREPARE_ORIENTATION as PREPARE_REFERENCE_ORIENTATION; ALIGN_ORIENTATION as ALIGN_REFERENCE_ORIENTATION;
          ORIENT_SELECTED_REFERENCE } from '../modules/local/orient_consensus'
include { PREPARE_PLASMID_SCREEN } from '../modules/local/plasmid_circular'

workflow CT_ASSEMBLER {
    take:
    reads
    fasta // Fixed common variant reference; NC_000117.1 by default.
    plasmid_panel
    chromosome_panel
    orientation_reference
    resources
    main:
    PREPARE_REFERENCE(fasta)
    common_reference = PREPARE_REFERENCE.out.reference
    SEQKIT_RAW(reads)
    host_filtered = reads
    if (!params.skip_host_removal) {
        KRAKEN2_REMOVE_HUMAN(reads, params.kraken_host_db_mount.toString(), true, false)
        host_filtered = KRAKEN2_REMOVE_HUMAN.out.unclassified_reads_fastq
    }
    if (params.skip_trimming) {
        trimmed = host_filtered
    } else {
        TRIMMOMATIC(host_filtered)
        trimmed = TRIMMOMATIC.out.trimmed_reads
    }
    SEQKIT_TRIMMED(trimmed)
    targeted = trimmed
    if (!params.skip_taxon_extraction) {
        KRAKEN2_KRAKEN2(trimmed, params.kraken_standard_db_mount.toString(), false, true)
        extraction_input = trimmed.join(KRAKEN2_KRAKEN2.out.classified_reads_assignment)
            .join(KRAKEN2_KRAKEN2.out.report)
        KRAKEN2_EXTRACT(extraction_input, params.kraken_taxid as long, params.kraken_include_parents)
        targeted = KRAKEN2_EXTRACT.out.extracted_fastqs
    }
    READ_FILTER_COUNTS(reads.join(host_filtered).join(trimmed).join(targeted),
                       file("${projectDir}/bin/read_filter_metrics.py",checkIfExists:true))
    target_positive = READ_FILTER_COUNTS.out.assembly_reads.filter { meta, reads, count -> count.toLong() > 0 }
        .map { meta, reads, count -> [meta, reads] }
    common_references = trimmed.map { meta, reads -> [meta] }.combine(common_reference)
    assembly_metadata = Channel.empty()
    preprocessing_metadata = Channel.empty()
    gap_helper = params.gap_filling_enabled && params.assembly_method == 'hybrid' ? file("${projectDir}/bin/gap_fill.py", checkIfExists:true) : []
    if (params.assembly_method == 'hybrid') {
        helper = file("${projectDir}/bin/hybrid_reference.py", checkIfExists: true)
        PREPARE_CHROMOSOME_PANEL(chromosome_panel, helper)
        SKETCH_CHROMOSOME_PANEL(PREPARE_CHROMOSOME_PANEL.out.panel)
        reference_reads = params.reference_read_source == 'target' ? READ_FILTER_COUNTS.out.assembly_reads : READ_FILTER_COUNTS.out.mapping_reads
        MATCH_CHROMOSOME_READS(reference_reads.filter { meta, reads, count -> count.toLong() > 0 }
            .map { meta, reads, count -> [meta, reads] }, SKETCH_CHROMOSOME_PANEL.out.sketch)
        EMPTY_REFERENCE_DISTANCES(reference_reads.filter { meta, reads, count -> count.toLong() == 0 }
            .map { meta, reads, count -> meta })
        SELECT_CHROMOSOME(MATCH_CHROMOSOME_READS.out.distances.mix(EMPTY_REFERENCE_DISTANCES.out.distances), PREPARE_CHROMOSOME_PANEL.out.panel, common_reference, helper)
        selected_references = SELECT_CHROMOSOME.out.selected
        if (params.orient_consensus) {
            reference_orientation_helper = file("${projectDir}/bin/orient_consensus.py", checkIfExists: true)
            PREPARE_REFERENCE_ORIENTATION(selected_references.map { meta, fa, selection -> [meta, fa] },
                                          orientation_reference, reference_orientation_helper)
            ALIGN_REFERENCE_ORIENTATION(PREPARE_REFERENCE_ORIENTATION.out.prepared)
            ORIENT_SELECTED_REFERENCE(selected_references.join(PREPARE_REFERENCE_ORIENTATION.out.prepared)
                .join(ALIGN_REFERENCE_ORIENTATION.out.alignment)
                .map { meta, fa, selection, target, ref, info, paf -> [meta, fa, selection, ref, info, paf] }, reference_orientation_helper)
            selected_references = ORIENT_SELECTED_REFERENCE.out.selected
        }
        assembly_reads = target_positive.map { meta, reads -> [meta, reads, meta.single_end ? 'raw_single' : 'raw_paired'] }
        if (params.assembly_read_correction || params.assembly_read_merging) {
            PREPROCESS_ASSEMBLY_READS(target_positive, file("${projectDir}/bin/assembly_preprocess.py", checkIfExists: true))
            assembly_reads = PREPROCESS_ASSEMBLY_READS.out.reads
            preprocessing_metadata = PREPROCESS_ASSEMBLY_READS.out.metadata
        }
        if (params.denovo_assembler == 'unicycler') {
            DENOVO_UNICYCLER(assembly_reads, helper)
            assembled_contigs = DENOVO_UNICYCLER.out.contigs
            denovo_status = Channel.empty()
        } else {
            DENOVO_SPADES(assembly_reads, helper)
            assembled_contigs = DENOVO_SPADES.out.contigs
            denovo_status = DENOVO_SPADES.out.assembly_status
        }
        EMPTY_ASSEMBLY_CONTIGS(READ_FILTER_COUNTS.out.assembly_reads.filter { meta, reads, count -> count.toLong() == 0 }
            .map { meta, reads, count -> meta })
        denovo_contigs = assembled_contigs.mix(EMPTY_ASSEMBLY_CONTIGS.out.contigs)
        contig_input = denovo_contigs.join(selected_references)
        ALIGN_CONTIGS(contig_input)
        hybrid_alignments = ALIGN_CONTIGS.out.alignments
        if (params.hybrid_divergent_rescue) {
            bridge_helper = file("${projectDir}/bin/divergent_contig_rescue.py", checkIfExists:true)
            PREPARE_BRIDGE_TILES(denovo_contigs, bridge_helper)
            ALIGN_BRIDGE_TILES(PREPARE_BRIDGE_TILES.out.tiles.join(selected_references))
            PROPOSE_DIVERGENT_CONTIGS(contig_input.join(hybrid_alignments)
                .join(ALIGN_BRIDGE_TILES.out.anchors), bridge_helper)
            ALIGN_DIVERGENT_BRIDGES(PROPOSE_DIVERGENT_CONTIGS.out.proposals)
            VALIDATE_DIVERGENT_CONTIGS(contig_input.join(hybrid_alignments)
                .join(ALIGN_DIVERGENT_BRIDGES.out.alignments).join(trimmed), bridge_helper)
            hybrid_alignments = VALIDATE_DIVERGENT_CONTIGS.out.alignments
        }
        BUILD_HYBRID_REFERENCE(contig_input.join(hybrid_alignments), helper)
        assembly_references = BUILD_HYBRID_REFERENCE.out.reference
        APPLY_DENOVO_STATUS(BUILD_HYBRID_REFERENCE.out.metadata.join(denovo_status, remainder: true)
            .map { meta, metadata, status -> [meta, metadata, status ?: []] }, helper)
        assembly_metadata = APPLY_DENOVO_STATUS.out.metadata
        ASSEMBLY_MAPPING(trimmed, assembly_references, 'gatk', true, denovo_contigs, gap_helper)
        COMMON_MAPPING(trimmed, common_references, params.variant_caller, false, Channel.empty(), gap_helper)
        common_variants = COMMON_MAPPING.out.variants
        common_bams = COMMON_MAPPING.out.final_bam
        common_coverage = COMMON_MAPPING.out.coverage
    } else {
        assembly_references = common_references
        ASSEMBLY_MAPPING(trimmed, assembly_references, params.variant_caller, true, Channel.empty(), gap_helper)
        common_variants = ASSEMBLY_MAPPING.out.variants
        common_bams = ASSEMBLY_MAPPING.out.final_bam
        common_coverage = ASSEMBLY_MAPPING.out.coverage
    }
    if (!params.skip_plasmid_detection) {
        PREPARE_PLASMID_PANEL(plasmid_panel)
        panel = PREPARE_PLASMID_PANEL.out.reference
        plasmid_fasta = panel.map { fa, fai, dict -> fa }
        PREPARE_PLASMID_SCREEN(plasmid_fasta, file("${projectDir}/bin/plasmids.py"))
        PLASMID_PANEL_BUILD(PREPARE_PLASMID_SCREEN.out.fasta.map { fa -> [[:], fa] })
        PLASMID_PANEL_ALIGN(trimmed, PLASMID_PANEL_BUILD.out.index, [[:], []], false, true)
        SELECT_PLASMID_REFERENCE(PLASMID_PANEL_ALIGN.out.bam, panel, common_reference, file("${projectDir}/bin/plasmids.py"))
        PLASMID_ASSEMBLY(trimmed, SELECT_PLASMID_REFERENCE.out.reference,
            SELECT_PLASMID_REFERENCE.out.rotated, SELECT_PLASMID_REFERENCE.out.candidate_target, plasmid_fasta)
        plasmid_reports = PLASMID_ASSEMBLY.out.detection.join(PLASMID_ASSEMBLY.out.consensus)
        plasmid_annotation_bams = PLASMID_ASSEMBLY.out.annotation_bams
    } else {
        plasmid_reports = reads.map { meta, reads -> [meta, [], []] }
        plasmid_annotation_bams = Channel.empty()
    }
    final_consensus = ASSEMBLY_MAPPING.out.fasta
    orientation_metadata = Channel.empty()
    if (params.orient_consensus) {
        orientation_helper = file("${projectDir}/bin/orient_consensus.py", checkIfExists: true)
        PREPARE_ORIENTATION(final_consensus, orientation_reference, orientation_helper)
        ALIGN_ORIENTATION(PREPARE_ORIENTATION.out.prepared)
        orientation_input = final_consensus.join(PREPARE_ORIENTATION.out.prepared).join(ALIGN_ORIENTATION.out.alignment)
            .map { meta, fa, target, ref, info, paf -> [meta, fa, ref, info, paf] }
        ORIENT_CONSENSUS(orientation_input, orientation_helper)
        final_consensus = ORIENT_CONSENSUS.out.consensus
        orientation_metadata = ORIENT_CONSENSUS.out.metadata
    }
    reporting_input = final_consensus.join(SEQKIT_RAW.out.stats).join(SEQKIT_TRIMMED.out.stats)
        .join(ASSEMBLY_MAPPING.out.aligned_bam).join(ASSEMBLY_MAPPING.out.final_bam)
        .join(ASSEMBLY_MAPPING.out.coverage).join(assembly_references)
        .join(common_variants).join(plasmid_reports)
        .map { meta, consensus, raw_stats, trim_stats, aligned, bam, bai, coverage, fa, fai, dict, vcf, tbi, mask, plasmid_report, plasmid_consensus ->
            [meta, consensus, raw_stats, trim_stats, aligned, bam, bai, coverage, fai, vcf, plasmid_report, plasmid_consensus]
        }
    CONSENSUS_REPORTING(reporting_input, common_reference, common_bams, common_coverage, trimmed,
                        reads.map { meta, reads -> meta.id }.collect(), assembly_metadata, ASSEMBLY_MAPPING.out.gapfill, ASSEMBLY_MAPPING.out.confidence, preprocessing_metadata, orientation_metadata, READ_FILTER_COUNTS.out.metrics, resources, plasmid_annotation_bams)
    emit:
    consensus = final_consensus
    variants = common_variants
    bam = common_bams
    assembly_bam = ASSEMBLY_MAPPING.out.final_bam
    coverage = ASSEMBLY_MAPPING.out.coverage
    summary_tsv = CONSENSUS_REPORTING.out.summary_tsv
}
