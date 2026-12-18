// CSV input takes precedence over directory discovery, as in CtGAP-nf.
workflow INPUT_READS {
    main:
    if (params.input_csv && params.input && params.input_csv.toString() != params.input.toString())
        error 'Provide --input_csv or --input, not two different CSV paths'
    def csv_input = params.input_csv ?: params.input
    if (csv_input) {
        if (csv_input instanceof Boolean) error '--input_csv/--input requires a CSV path'
        def samplesheet = file(csv_input, checkIfExists: true)
        entries = Channel.fromPath(samplesheet)
            .splitCsv(header: true, sep: ',')
            .map { row -> csv_entry(row, samplesheet) }
            .ifEmpty { error "The samplesheet contains no samples: ${csv_input}" }
        source = csv_input.toString()
    } else {
        if (!params.indir || params.indir instanceof Boolean)
            error 'Please provide --indir /path/to/fastqs or --input_csv samplesheet.csv'
        def directory = params.indir.toString().replaceAll(/\/$/, '')
        if (!directory.contains('://') && !file(directory).isDirectory())
            error "FASTQ directory does not exist or is not a directory: ${directory}"
        def flag = params.truncate_sample_names.toString()
        if (!(flag in ['true', 'false'])) error '--truncate_sample_names must be true or false'
        def truncate = flag.toBoolean()
        entries = Channel.fromFilePairs("${directory}/*_{R,}{1,2}{,_001}.fastq.gz", size: -1)
            .map { id, files -> directory_entry(id, files, truncate) }
            .ifEmpty { error "No paired FASTQ files found in ${directory}; expected *_R{1,2}.fastq.gz or *_{1,2}.fastq.gz (optionally with _001)" }
        source = directory
    }
    // Group before emitting reads so duplicate IDs fail before analysis tasks start.
    reads = entries.groupTuple().map { id, sets ->
        if (sets.size() != 1) {
            def advice = csv_input ? 'Use one CSV row per sample.' :
                'Combine lanes, rename files, or use --truncate_sample_names false to preserve full names.'
            error "Duplicate sample name '${id}' found in ${source} (${sets.size()} read sets). ${advice}"
        }
        [[id: id, single_end: sets[0].size() == 1], sets[0]]
    }

    emit:
    reads
}

def checked_id(value) {
    def id = value?.toString()?.trim()
    if (!id || !(id ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/))
        error "Invalid sample name '${id}': use letters, numbers, underscores, dots or hyphens"
    id
}

def csv_entry(row, samplesheet) {
    if (!row.keySet().containsAll(['sample', 'fastq_1', 'fastq_2']))
        error 'The samplesheet requires sample,fastq_1,fastq_2 columns'
    def id = checked_id(row.sample)
    def paths = [row.fastq_1?.trim(), row.fastq_2?.trim()]
    if (!paths[0]) error "Missing fastq_1 for sample '${id}'"
    def reads = paths.findAll { it }.collect { path ->
        if (!(path ==~ /.*\.(fastq|fq)(\.gz)?/)) error "Expected a FASTQ file for '${id}': ${path}"
        // Upstream modules interpolate staged filenames into shell commands.
        if (!(path ==~ /[A-Za-z0-9_\/.:@+=,-]+/)) error "Unsupported characters in FASTQ path: ${path}"
        def resolved = path.startsWith('/') || path.contains('://') ? path : samplesheet.parent.resolve(path).toString()
        file(resolved, checkIfExists: true)
    }
    if (reads.size() == 2 && reads[0] == reads[1]) error "Read mates must be different files for '${id}'"
    [id, reads]
}

def directory_entry(id, files, truncate) {
    if (files.size() != 2)
        error "Expected one R1 and one R2 for '${id}', but found ${files.size()} file(s): ${files*.name.join(', ')}"
    def mates = [:]
    files.each { path ->
        def match = path.name =~ /_(?:R)?([12])(?:_001)?\.fastq\.gz$/
        if (!match.find()) error "Cannot identify FASTQ mate: ${path}"
        def mate = match.group(1).toInteger()
        if (mates.containsKey(mate)) error "Multiple R${mate} files found for '${id}'; expected one R1 and one R2"
        mates[mate] = path
    }
    if (!mates.containsKey(1) || !mates.containsKey(2)) error "Missing R1 or R2 for '${id}'"
    // Preserve the Illumina sample identifier so replicate libraries stay distinct.
    def clean = truncate ? id.replaceAll(/(_S\d+)(?:_L\d+.*)?$/, '$1') : id
    [checked_id(clean), [mates[1], mates[2]]]
}
