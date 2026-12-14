process PREPARE_ORIENTATION {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(consensus)
    path reference, stageAs: 'common/*'
    path helper
    output:
    tuple val(meta), path('orientation_target.fasta'), path('orientation_reference.fasta'), path('orientation_input.json'), emit: prepared
    script:
    """
    python3 ${helper} prepare --sample ${meta.id} --consensus ${consensus} --reference ${reference}
    """
}

process ALIGN_ORIENTATION {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    input:
    tuple val(meta), path(target), path(reference), path(info)
    output:
    tuple val(meta), path("${meta.id}.orientation.paf"), emit: alignment
    script:
    """
    if [ -s ${target} ]; then
        minimap2 -x asm5 -c --cs=long --secondary=yes -N 10 -p 0.8 -t ${task.cpus} \\
            ${target} ${reference} > ${meta.id}.orientation.paf
    else
        : > ${meta.id}.orientation.paf
    fi
    """
}

process ORIENT_CONSENSUS {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(consensus, stageAs: 'unoriented/*'), path(reference), path(info), path(paf)
    path helper
    output:
    tuple val(meta), path("${meta.id}.consensus.fa"), emit: consensus
    tuple val(meta), path("${meta.id}.orientation.json"), emit: metadata
    script:
    """
    python3 ${helper} orient --sample ${meta.id} --consensus ${consensus} --reference ${reference} \\
        --info ${info} --paf ${paf} --min-fraction ${params.orientation_min_fraction} \\
        --min-identity ${params.orientation_min_identity} --max-origin-gap ${params.orientation_max_origin_gap} \\
        --min-alignment ${params.orientation_min_alignment}
    """
}

process ORIENT_SELECTED_REFERENCE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    tuple val(meta), path(selected, stageAs: 'original/*'), path(selection, stageAs: 'original/*'), path(reference), path(info), path(paf)
    path helper
    output:
    tuple val(meta), path('selected.oriented.fasta'), path("${meta.id}.selection.oriented.json"), emit: selected
    tuple val(meta), path("${meta.id}.reference_orientation.json"), emit: metadata
    script:
    """
    python3 ${helper} orient --sample ${meta.id} --consensus ${selected} --reference ${reference} \\
        --info ${info} --paf ${paf} --min-fraction ${params.orientation_min_fraction} \\
        --min-identity ${params.orientation_min_identity} --max-origin-gap ${params.orientation_max_origin_gap} \\
        --min-alignment ${params.orientation_min_alignment}
    mv ${meta.id}.consensus.fa selected.oriented.fasta
    mv ${meta.id}.orientation.json ${meta.id}.reference_orientation.json
    python3 - '${selection}' '${meta.id}' <<'PY'
    import hashlib, json, sys
    from pathlib import Path
    data = json.loads(Path(sys.argv[1]).read_text())
    data['raw_selected_sequence_sha256'] = data['selected_sequence_sha256']
    data['selected_reference_orientation'] = json.loads(Path(sys.argv[2] + '.reference_orientation.json').read_text())
    records = {}
    for line in Path('selected.oriented.fasta').read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            records[name] = ''
        else:
            records[name] += line
    data['selected_sequence_sha256'] = {name: hashlib.sha256(sequence.encode()).hexdigest() for name, sequence in records.items()}
    Path(sys.argv[2] + '.selection.oriented.json').write_text(json.dumps(data, indent=2) + '\\n')
    PY
    """
}
