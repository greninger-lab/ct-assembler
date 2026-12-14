nextflow.enable.dsl=2
include { ROBUST_OMPA_TYPING } from '../workflows/ompa_typing'
// CSV: sample,consensus,fastq_1,fastq_2 (empty second file for single-end input).
workflow {
    if (!params.benchmark_input) error 'Supply --benchmark_input CSV'
    entries=Channel.fromPath(params.benchmark_input,checkIfExists:true).splitCsv(header:true)
    input=entries.map {row ->
        def paired=row.fastq_2 && row.fastq_2.toString().trim()
        def reads=paired ? [file(row.fastq_1,checkIfExists:true),file(row.fastq_2,checkIfExists:true)] : [file(row.fastq_1,checkIfExists:true)]
        [[id:row.sample,single_end:!paired],file(row.consensus,checkIfExists:true),reads]
    }
    ROBUST_OMPA_TYPING(input.map {meta,fa,reads->[meta,fa]},input.map {meta,fa,reads->[meta,reads]},
        file(params.benchmark_database ?: "${projectDir}/../assets/typing",checkIfExists:true))
}
