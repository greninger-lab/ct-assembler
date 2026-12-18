#!/usr/bin/env nextflow

nextflow.enable.dsl = 2
include { CT_ASSEMBLER } from './workflows/ct_assembler'
include { INPUT_READS } from './workflows/input_reads'

workflow {
    if (params.consensus_circular_window == null || !params.consensus_circular_window.toString().isInteger() || params.consensus_circular_window.toInteger()<1)
        error '--consensus_circular_window must be a positive integer'
    if (params.help) {
        log.info '''
ct-assembler: Chlamydia trachomatis hybrid-reference assembly and common-reference variant calling

nextflow run greninger-lab/ct-assembler -r main --indir /path/to/fastqs --outdir results -profile docker
nextflow run greninger-lab/ct-assembler -r main --input_csv samplesheet.csv --outdir results -profile docker

Input:    --indir directory (default: ../fastq relative to the pipeline)
          --input_csv CSV with sample,fastq_1,fastq_2 columns (overrides --indir)
          --input is an alias for --input_csv
          --truncate_sample_names false (keep lane and subsequent directory-derived suffixes)
Optional: --fasta reference.fasta (common variant reference; default: NC_000117.1)
          --assembly_method hybrid (default; use reference for the original method)
          --denovo_assembler spades (default; alternative: unicycler)
          --unicycler_mode normal --unicycler_depth_filter 0
          --chromosome_panel chromosomes.fasta.gz (default: curated complete, unambiguous Ct RefSeq chromosomes)
          --hybrid_alignment_preset asm20 (alternatives: asm10 or asm5)
          --hybrid_divergent_rescue false (disable anchored, read-validated contig bridges)
          --reference_read_source target (default; host_filtered restores broader read matching)
          --variant_caller gatk (or parabricks with -profile docker_batch,parabricks)
          --parabricks_gpus 1 --parabricks_cpus 8 --parabricks_memory 64.GB
          --gap_filling_enabled false (disable read-supported gap filling)
          --gap_fill_reference_repeats false (retain contig-only repeat rescue)
          --gap_fill_tandem_repeats false (disable complex tandem-repeat rescue)
          --assembly_read_correction --assembly_read_merging (optional assembly-only preprocessing)
          --orient_consensus false (disable chromosome normalization to NC_000117.1)
          --plasmid_panel plasmids.fasta (default: nonredundant NCBI plasmid panel)
          --plasmid_mlst_enabled true --plasmid_mlst_db /container/path/to/plasmid
          --skip_plasmid_detection
          --plasmid_min_reads 20 --plasmid_min_breadth 0.90
          --max_reads 4000000 (mapped reads; 0 disables subsampling)
          --subsample_seed 42
          --min_depth 5 --min_base_quality 20 --min_mapping_quality 20
          --min_variant_quality 30 --variant_af 0.6
          --ompa_sample_aware_markers false (restore catalogue-only marker verification)
          --consensus_confidence_enabled false (restore depth-only reference-base acceptance)
          --consensus_min_gq 20 --consensus_indel_flank 10
          --consensus_resolve_deletions false (retain depth masks inside accepted deletions)
          --consensus_circular_recovery false (disable rotated-boundary validation)
          --consensus_circular_window 1000
          --skip_dedup (for amplicon libraries)
          --skip_trimming (for pretrimmed reads)
          --skip_host_removal --skip_taxon_extraction (bypass Kraken2 filtering)
          --kraken_host_db_mount /container/path/to/human-only/database
          --kraken_standard_db_mount /container/path/to/standard/database
          --kraken_taxid 813 --kraken_include_parents true
          --max_cpus 8 --max_memory 32.GB
          --resources_base /path/to/ct-assembler/resources
          --bakta_db /container/path/to/db-light --annotation_enabled false
          --mlst_db /container/path/to/pubmlst/snapshot --mlst_enabled false
          --mlst_enabled false --ct_typing_enabled false
          --ompa_typing_enabled false (disable experimental full-locus/read-supported genovar typing)
          --ompa_db /path/to/curated/ompA/panel
          --mixed_detection_enabled false

Directory mode pairs *_R{1,2}.fastq.gz or *_{1,2}.fastq.gz, optionally with
_001 before .fastq.gz. Names retain _S##; lane and subsequent suffixes are removed.
CSV IDs are preserved; leave fastq_2 empty for single-end reads. Relative
CSV read paths resolve against the samplesheet directory. Use -resume to reuse tasks.
'''
    } else {
        if (!params.outdir) error 'Please provide --outdir'
        if (!(params.assembly_method in ['hybrid', 'reference'])) error '--assembly_method must be hybrid or reference'
        if (!(params.denovo_assembler in ['spades','unicycler'])) error '--denovo_assembler must be spades or unicycler'
        if (!(params.reference_read_source in ['target','host_filtered'])) error '--reference_read_source must be target or host_filtered'
        if (!(params.hybrid_alignment_preset in ['asm5','asm10','asm20'])) error '--hybrid_alignment_preset must be asm5, asm10 or asm20'
        if (!(params.unicycler_mode in ['conservative','normal','bold'])) error '--unicycler_mode must be conservative, normal or bold'
        if (!params.unicycler_depth_filter.toString().isNumber() || params.unicycler_depth_filter.toDouble() < 0 || params.unicycler_depth_filter.toDouble() > 1) error '--unicycler_depth_filter must be between 0 and 1'
        if (!(params.consensus_min_gq.toString() ==~ /[0-9]+/) || params.consensus_min_gq.toInteger() > 99) error '--consensus_min_gq must be an integer from 0 to 99'
        if (!(params.consensus_indel_flank.toString() ==~ /[0-9]+/)) error '--consensus_indel_flank must be a non-negative integer'
        if (!(params.variant_caller in ['gatk', 'parabricks'])) error '--variant_caller must be gatk or parabricks'
        if (params.assembly_method != 'hybrid' && (params.assembly_read_correction || params.assembly_read_merging))
            error 'Assembly read correction and merging require --assembly_method hybrid'
        for (name in ['reference_min_shared_hashes', 'hybrid_min_alignment', 'hybrid_max_indel', 'parabricks_gpus', 'parabricks_cpus', 'assembly_genome_size', 'assembly_merge_min_overlap', 'assembly_merge_max_overlap', 'orientation_min_alignment']) {
            if (!(params[name].toString() ==~ /[0-9]+/) || params[name].toInteger() < 1)
                error "--${name} must be a positive integer"
        }
        if (params.assembly_merge_max_overlap.toInteger() < params.assembly_merge_min_overlap.toInteger())
            error '--assembly_merge_max_overlap must be at least --assembly_merge_min_overlap'
        if (!params.assembly_merge_max_mismatch.toString().isNumber() || params.assembly_merge_max_mismatch.toDouble() < 0 || params.assembly_merge_max_mismatch.toDouble() > 0.25)
            error '--assembly_merge_max_mismatch must be between 0 and 0.25'
        if (!(params.hybrid_min_mapq.toString() ==~ /[0-9]+/) || params.hybrid_min_mapq.toInteger() > 60)
            error '--hybrid_min_mapq must be between 0 and 60'
        for (name in ['reference_max_mash_distance', 'reference_max_mash_pvalue', 'hybrid_min_identity', 'gap_fill_min_identity', 'orientation_min_fraction', 'orientation_min_identity']) {
            if (!params[name].toString().isNumber() || params[name].toDouble() <= 0 || params[name].toDouble() > 1)
                error "--${name} must be greater than 0 and at most 1"
        }
        if (!(params.orientation_max_origin_gap.toString() ==~ /[0-9]+/)) error '--orientation_max_origin_gap must be non-negative'
        if (!params.gap_fill_min_fraction.toString().isNumber() || params.gap_fill_min_fraction.toDouble() <= 0.5 || params.gap_fill_min_fraction.toDouble() > 1)
            error '--gap_fill_min_fraction must be greater than 0.5 and at most 1'
        for (name in ['min_depth', 'max_cpus', 'plasmid_min_reads', 'plasmid_min_diagnostic_sites', 'mixed_min_depth', 'mixed_min_strand_reads']) {
            if (!(params[name].toString() ==~ /[0-9]+/) || params[name].toInteger() < 1)
                error "--${name} must be a positive integer"
        }
        for (name in ['max_reads', 'subsample_seed', 'min_base_quality', 'min_mapping_quality', 'min_variant_quality']) {
            if (!(params[name].toString() ==~ /[0-9]+/)) error "--${name} must be a non-negative integer"
        }
        if (!params.variant_af.toString().isNumber() || params.variant_af.toDouble() <= 0.5 || params.variant_af.toDouble() > 1)
            error '--variant_af must be greater than 0.5 and at most 1'
        if (!params.plasmid_min_breadth.toString().isNumber() || params.plasmid_min_breadth.toDouble() <= 0 || params.plasmid_min_breadth.toDouble() > 1)
            error '--plasmid_min_breadth must be greater than 0 and at most 1'
        for (name in ['annotation_min_coverage']) {
            if (!params[name].toString().isNumber() || params[name].toDouble() <= 0 || params[name].toDouble() > 100)
                error "--${name} must be greater than 0 and at most 100"
        }
        for (name in ['ct_typing_min_called_fraction', 'min_final_called_fraction']) {
            if (!params[name].toString().isNumber() || params[name].toDouble() <= 0 || params[name].toDouble() > 1)
                error "--${name} must be greater than 0 and at most 1"
        }
        if (!params.mixed_min_af.toString().isNumber() || !params.mixed_max_af.toString().isNumber() ||
            params.mixed_min_af.toDouble() <= 0 || params.mixed_min_af.toDouble() >= params.mixed_max_af.toDouble() || params.mixed_max_af.toDouble() >= 1)
            error 'Mixed allele-frequency bounds must satisfy 0 < mixed_min_af < mixed_max_af < 1'
        if (!(params.mixed_het_threshold.toString() ==~ /[0-9]+/)) error '--mixed_het_threshold must be a non-negative integer'

        // These locations may exist only on the Batch containers' S3 mount.
        // Validate parameter values here; filesystem checks belong inside tasks.
        def mounted_resources = []
        if (!params.skip_host_removal) mounted_resources += ['kraken_host_db_mount']
        if (!params.skip_taxon_extraction) mounted_resources += ['kraken_standard_db_mount']
        for (name in ['ompa_min_callable_fraction','ompa_min_identity','ompa_min_allele_fraction','ompa_min_diagnostic_fraction']) {
            if (!params[name].toString().isNumber() || params[name].toDouble() <= 0 || params[name].toDouble() > 1)
                error "--${name} must be greater than 0 and at most 1"
        }
        for (name in ['ompa_min_depth','ompa_min_diagnostic_sites','ompa_mixed_min_sites']) {
            if (!(params[name].toString() ==~ /[0-9]+/) || params[name].toLong() < 1) error "--${name} must be a positive integer"
        }
        if (!(params.kraken_taxid.toString() ==~ /[0-9]+/) || params.kraken_taxid.toLong() < 1)
            error '--kraken_taxid must be a positive NCBI taxonomy ID'
        // Resolve dependent locations AFTER command-line/custom-config overrides.
        if (params.resources_base == null || params.resources_base instanceof Boolean || !params.resources_base.toString().trim())
            error '--resources_base must specify the resource directory inside task containers'
        def bakta_db = params.bakta_db == null ? "${params.resources_base}/bakta/6.0-light/db-light" : params.bakta_db
        def mlst_db = params.mlst_db == null ? "${params.resources_base}/pubmlst/2026-12-09-authenticated" : params.mlst_db
        def plasmid_mlst_db = params.plasmid_mlst_db == null ? "${mlst_db}/plasmid" : params.plasmid_mlst_db
        def mlst_enabled = params.typing_enabled == null ? params.mlst_enabled : params.typing_enabled
        if (params.typing_enabled != null)
            log.warn '--typing_enabled is deprecated; use --mlst_enabled. ompA typing has its own --ompa_typing_enabled flag.'
        def resources = [bakta_db:bakta_db,mlst_db:mlst_db,plasmid_mlst_db:plasmid_mlst_db,mlst_enabled:mlst_enabled]
        log.debug "Database locations: bakta=${bakta_db}; mlst=${mlst_db}; plasmid=${plasmid_mlst_db}"
        if (params.annotation_enabled) mounted_resources += ['bakta_db']
        if (mlst_enabled) mounted_resources += ['mlst_db']
        if (params.plasmid_mlst_enabled && !params.skip_plasmid_detection) mounted_resources += ['plasmid_mlst_db']
        for (name in mounted_resources) {
            def value = resources.containsKey(name) ? resources[name] : params[name]
            if (value == null || value instanceof Boolean || !value.toString().trim())
                error "--${name} must specify a resource location inside the task container"
        }

        def fasta = file(params.fasta, checkIfExists: true)
        def panel = params.skip_plasmid_detection ? [] : file(params.plasmid_panel, checkIfExists: true)
        INPUT_READS()
        def chromosomes = params.assembly_method == 'hybrid' ? file(params.chromosome_panel, checkIfExists: true) : []
        def orientation = params.orient_consensus ? file(params.orientation_reference, checkIfExists: true) : []
        CT_ASSEMBLER(INPUT_READS.out.reads, Channel.value(fasta), Channel.value(panel), Channel.value(chromosomes), Channel.value(orientation), resources)
    }
}
