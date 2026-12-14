process COVERAGE_MASK {
    tag "${meta.id}"
    label 'process_low'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(meta), path(bam), path(bai), path(fasta), path(fai), path(dict)

    output:
    tuple val(meta), path("${meta.id}.low_depth.bed"), emit: mask
    tuple val(meta), path("${meta.id}.coverage.tsv"), emit: coverage
    path 'versions.yml', emit: versions

    script:
    """
    samtools depth -aa -s -J -G 0xF04 -q ${params.min_base_quality} -Q ${params.min_mapping_quality} ${bam} > depth.tsv
    awk -v threshold=${params.min_depth} '
        function flush() { if (open) print chrom "\\t" start "\\t" stop; open=0 }
        \$3 < threshold {
            if (open && chrom==\$1 && stop==\$2-1) { stop=\$2 }
            else { flush(); chrom=\$1; start=\$2-1; stop=\$2; open=1 }
            next
        }
        { flush() }
        END { flush() }
    ' depth.tsv > ${meta.id}.low_depth.bed
    awk -v sample=${meta.id} -v threshold=${params.min_depth} '
        BEGIN { OFS="\\t"; print "sample", "contig", "length", "mean_depth", "percent_callable", "percent_covered" }
        NR==FNR { order[++n]=\$1; length_by_contig[\$1]=\$2; next }
        { sum[\$1]+=\$3; if (\$3>=threshold) covered[\$1]++; if (\$3>0) observed[\$1]++ }
        END { for (i=1; i<=n; i++) { c=order[i]; print sample, c, length_by_contig[c], sum[c]/length_by_contig[c], 100*covered[c]/length_by_contig[c], 100*observed[c]/length_by_contig[c] } }
    ' ${fai} depth.tsv > ${meta.id}.coverage.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -n1 | cut -d' ' -f2)
    END_VERSIONS
    """
}
