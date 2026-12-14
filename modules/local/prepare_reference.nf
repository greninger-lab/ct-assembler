process PREPARE_REFERENCE {
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    path fasta, stageAs: 'input_reference.fasta'

    output:
    tuple path('reference.fasta'), path('reference.fasta.fai'), path('reference.dict'), emit: reference
    path 'versions.yml', emit: versions

    script:
    """
    cp ${fasta} reference.fasta
    samtools faidx reference.fasta
    samtools dict -o reference.dict reference.fasta
    test -s reference.fasta.fai
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
