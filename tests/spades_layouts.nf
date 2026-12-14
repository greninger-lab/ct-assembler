nextflow.enable.dsl = 2
include { DENOVO_SPADES } from '../workflows/denovo_spades'
params.fixture_dir = null

workflow {
    if (!params.fixture_dir) error 'Supply --fixture_dir'
    def root = params.fixture_dir.toString()
    def layouts = ['raw_paired', 'raw_single', 'paired_merged', 'merged_only']
    def rows = layouts.collect { layout ->
        def names = layout == 'raw_paired' ? ['R1.fastq.gz','R2.fastq.gz'] : layout == 'raw_single' ? ['single.fastq.gz'] :
            layout == 'paired_merged' ? ['assembly_1.fastq.gz','assembly_2.fastq.gz','assembly_merged.fastq.gz'] : ['assembly_merged.fastq.gz']
        [[id:layout, single_end:layout == 'raw_single'], names.collect { file("${root}/${layout}/${it}",checkIfExists:true) }, layout]
    }
    DENOVO_SPADES(Channel.fromList(rows), file("${projectDir}/../bin/hybrid_reference.py",checkIfExists:true))
}
