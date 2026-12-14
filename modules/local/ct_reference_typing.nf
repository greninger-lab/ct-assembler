process PREPARE_CT_TYPING_PANEL {
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'
    input:
    path panel
    path helper
    output:
    path 'references', emit: references
    path 'reference_panel.json', emit: metadata
    script:
    """
    python3 - '${helper}' '${panel}' <<'PY'
    import hashlib, importlib.util, json, sys
    from pathlib import Path
    spec = importlib.util.spec_from_file_location('hybrid', sys.argv[1])
    helper = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(helper)
    records = helper.read_fasta(sys.argv[2])
    if not records:
        raise ValueError('Empty chromosome panel for reference comparison')
    Path('references').mkdir()
    metadata = []
    for accession, sequence in records.items():
        sequence = helper.normalize(sequence)
        helper.write_fasta(Path('references') / (accession + '.fasta'), {accession: sequence})
        metadata.append(dict(accession=accession, length=len(sequence), sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest()))
    Path('reference_panel.json').write_text(json.dumps(dict(source_panel=Path(sys.argv[2]).name,
        source_sha256=hashlib.sha256(Path(sys.argv[2]).read_bytes()).hexdigest(), references=metadata), indent=2) + '\\n')
    PY
    """
}

process CT_REFERENCE_SKETCH {
    label 'process_low'
    container 'quay.io/biocontainers/mash:2.3--hf85e966_11'
    input:
    path references
    output:
    path 'ct_references.msh', emit: sketch
    script:
    def references_arg = "'" + references.toString().replace("'", /'"'"'/) + "'"
    """
    find -L ${references_arg} -maxdepth 1 -type f \\
        \\( -name '*.fasta' -o -name '*.fna' -o -name '*.fa' \\) | sort > references.list
    test -s references.list
    mash sketch -k 31 -s 50000 -l references.list -o ct_references
    """
}

process CT_MASH {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mash:2.3--hf85e966_11'
    input:
    tuple val(meta), path(consensus)
    path sketch
    output:
    tuple val(meta), path("${meta.id}.mash.tsv"), emit: distances
    script:
    """
    mash sketch -k 31 -s 50000 ${consensus} -o query
    mash dist ${sketch} query.msh > ${meta.id}.mash.tsv
    """
}

process CT_FASTANI {
    tag "${meta.id}"
    label 'process_medium'
    container 'quay.io/biocontainers/fastani:1.34--hb66fcc3_7'
    input:
    tuple val(meta), path(consensus)
    path references
    output:
    tuple val(meta), path("${meta.id}.ani.tsv"), emit: ani
    script:
    def references_arg = "'" + references.toString().replace("'", /'"'"'/) + "'"
    """
    find -L ${references_arg} -maxdepth 1 -type f \\
        \\( -name '*.fasta' -o -name '*.fna' -o -name '*.fa' \\) | sort > references.list
    test -s references.list
    fastANI -q ${consensus} --rl references.list --fragLen 3000 --minFraction 0.3 \\
        --threads ${task.cpus} -o ${meta.id}.ani.tsv
    # A successful run with no qualifying ANI matches may not create a file.
    if [ ! -e ${meta.id}.ani.tsv ]; then touch ${meta.id}.ani.tsv; fi
    """
}
