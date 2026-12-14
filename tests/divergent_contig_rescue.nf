nextflow.enable.dsl=2
include { PREPARE_BRIDGE_TILES; ALIGN_BRIDGE_TILES; PROPOSE_DIVERGENT_CONTIGS;
          ALIGN_DIVERGENT_BRIDGES; VALIDATE_DIVERGENT_CONTIGS; BUILD_HYBRID_REFERENCE } from '../modules/local/hybrid_assembly'

// CSV: sample,contigs,reference,selection,paf,fastq_1,fastq_2
workflow {
    if (!params.benchmark_input) error 'Supply --benchmark_input CSV'
    records = Channel.fromPath(params.benchmark_input,checkIfExists:true).splitCsv(header:true)
        .map { row ->
            def paired = row.fastq_2 && row.fastq_2.toString().trim()
            def meta = [id:row.sample,single_end:!paired,bridge_read_source:'ct_extracted_benchmark']
            def reads = paired ? [file(row.fastq_1,checkIfExists:true),file(row.fastq_2,checkIfExists:true)] : [file(row.fastq_1,checkIfExists:true)]
            [meta,file(row.contigs,checkIfExists:true),file(row.reference,checkIfExists:true),
             file(row.selection,checkIfExists:true),file(row.paf,checkIfExists:true),reads]
        }
    input = records.map {meta,c,r,s,p,reads->[meta,c,r,s,p]}
    helper=file("${projectDir}/../bin/divergent_contig_rescue.py",checkIfExists:true)
    PREPARE_BRIDGE_TILES(input.map {meta,c,r,s,p->[meta,c]},helper)
    ALIGN_BRIDGE_TILES(PREPARE_BRIDGE_TILES.out.tiles.join(input.map {meta,c,r,s,p->[meta,r,s]}))
    PROPOSE_DIVERGENT_CONTIGS(input.join(ALIGN_BRIDGE_TILES.out.anchors),helper)
    ALIGN_DIVERGENT_BRIDGES(PROPOSE_DIVERGENT_CONTIGS.out.proposals)
    VALIDATE_DIVERGENT_CONTIGS(input.join(ALIGN_DIVERGENT_BRIDGES.out.alignments)
        .join(records.map {meta,c,r,s,p,reads->[meta,reads]}),helper)
    BUILD_HYBRID_REFERENCE(input.map {meta,c,r,s,p->[meta,c,r,s]}
        .join(VALIDATE_DIVERGENT_CONTIGS.out.alignments),file("${projectDir}/../bin/hybrid_reference.py",checkIfExists:true))
}
