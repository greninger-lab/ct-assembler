process SELECT_PLASMID_REFERENCE {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/mulled-v2-ac74a7f02cebcfcc07d8e8d1d750af9c83b4d45a:f70b31a2db15c023d641c32f433fb02cd04df5a6-0'

    input:
    tuple val(meta), path(bam)
    tuple path(panel, stageAs: 'panel/*'), path(panel_fai, stageAs: 'panel/*'), path(panel_dict, stageAs: 'panel/*')
    tuple path(chromosome, stageAs: 'chromosome/*'), path(chromosome_fai, stageAs: 'chromosome/*'), path(chromosome_dict, stageAs: 'chromosome/*')
    path script_file

    output:
    tuple val(meta), path('reference.fasta'), path('reference.fasta.fai'), path('reference.dict'), path('selected.bed'), path("${meta.id}.selection.json"), path("${meta.id}.screen.tsv"), emit: reference
    tuple val(meta), path('reference.rotated.fasta'), path('reference.rotated.fasta.fai'), path('reference.rotated.dict'), path('selected.rotated.bed'), path("${meta.id}.selection.json"), path("${meta.id}.screen.tsv"), emit: rotated
    tuple val(meta), path('candidate_target.fasta'), emit: candidate_target

    script:
    """
    samtools sort -n -@ ${task.cpus} -O SAM ${bam} \\
        | python3 ${script_file} select --panel ${panel} --chromosome ${chromosome} --sample ${meta.id}
    samtools faidx reference.fasta
    samtools dict -o reference.dict reference.fasta
    samtools faidx reference.rotated.fasta
    samtools dict -o reference.rotated.dict reference.rotated.fasta
    """
}
