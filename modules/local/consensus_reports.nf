process CONSENSUS_REPORTS {
    tag 'all_samples'
    label 'process_low'
    container 'quay.io/jefffurlong/pandas-reportlab@sha256:b44e635d5e49a162277c9c64aebd7d53010b405c05bea2b9bf56a2c2ba6e498e'
    input:
    val samples
    tuple val(records), path(metrics, stageAs: 'metrics/????/*')
    path helper
    val settings
    output:
    path 'ct_assembler_all_samples_summary.csv', emit: summary
    path 'ct_assembler_all_samples_summary.tsv', emit: summary_tsv
    path 'ct_assembler_summary.tsv', emit: final_summary
    path 'ct_assembler_summary_columns.txt', emit: columns
    path 'ct_assembler_batch_summary.txt', emit: batch
    path 'read_filtering_summary.tsv', emit: read_filtering
    path 'annotation_summary.tsv', emit: annotation
    path 'plasmid_summary.tsv', emit: plasmid
    path 'plasmid_mlst_summary.tsv', emit: plasmid_mlst
    path 'mixed_detection_summary.tsv', emit: mixed
    path 'mixed_allele_sites.tsv', emit: mixed_sites
    path 'ompa_typing_summary.tsv', emit: ompa
    path 'typing_summary.tsv', emit: typing
    path '*_ct_assembler_report.pdf', emit: per_sample
    path '*.summary.json', emit: sample_summaries
    script:
    """
    cat > manifest.json <<'MANIFEST'
    ${groovy.json.JsonOutput.toJson([samples: samples, records: records, paths: metrics.collect { it.toString() }, settings: settings])}
    MANIFEST
    python3 ${helper} batch --manifest manifest.json
    """
}
