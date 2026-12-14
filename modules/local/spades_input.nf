process PREPARE_SPADES_DATASET {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(reads), val(layout)
    output:
    tuple val(meta), path(reads), path('spades.dataset.json'), emit: dataset
    script:
    def files = reads instanceof List ? reads : [reads]
    def prepared = !layout.startsWith('raw_')
    def first = prepared ? files.find { it.name == 'assembly_1.fastq.gz' } : files[0]
    def second = prepared ? files.find { it.name == 'assembly_2.fastq.gz' } : files.size() > 1 ? files[1] : null
    def merged = files.find { it.name == 'assembly_merged.fastq.gz' }
    def library
    if (layout in ['single', 'raw_single'] && first && files.size() == 1)
        library = [type:'single', 'single reads':[first.name]]
    else if (layout == 'merged_only' && merged && files.size() == 1)
        library = [type:'single', 'single reads':[merged.name]]
    else if (layout in ['paired', 'raw_paired', 'paired_merged'] && first && second) {
        library = [type:'paired-end', orientation:'fr', 'left reads':[first.name], 'right reads':[second.name]]
        if (layout == 'paired_merged' && merged && files.size() == 3) library['merged reads'] = [merged.name]
        else if (layout == 'paired_merged' || files.size() != 2) error "Invalid SPAdes read layout: ${layout}"
    } else error "Unknown or incomplete SPAdes read layout: ${layout}"
    def dataset = groovy.json.JsonOutput.toJson([library])
    """
    cat > spades.dataset.json <<'SPADES_DATASET'
    ${dataset}
    SPADES_DATASET
    """
}

process FINALIZE_SPADES_CONTIGS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(contigs), path(status)
    path helper
    output:
    tuple val(meta), path("${meta.id}.contigs.fasta"), emit: contigs
    script:
    """
    python3 - ${helper} ${contigs} ${meta.id}.contigs.fasta '${status ?: ''}' '${meta.id}' <<'PY'
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location('hybrid', sys.argv[1])
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    helper.finalize_assembly_contigs(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    PY
    """
}

process APPLY_DENOVO_STATUS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(metadata), path(status)
    path helper
    output:
    tuple val(meta), path("${meta.id}.assembly.json"), emit: metadata
    script:
    """
    python3 - ${helper} ${metadata} '${status ?: ''}' '${meta.id}' ${meta.id}.assembly.json <<'PY'
    import importlib.util, sys
    spec = importlib.util.spec_from_file_location('hybrid', sys.argv[1])
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    helper.apply_denovo_status(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
    PY
    """
}
