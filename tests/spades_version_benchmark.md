# SPAdes 3.15.5 versus 4.3.0

Both versions used identical CtGAP fastp-trimmed paired reads, four CPU threads,
an 8 GB SPAdes memory setting, `--only-assembler`, default k-mers and no
downsampling. CHIR_019C may be a culture isolate; its library type is unconfirmed.
CHIR_019SPNT's library type is unknown. These tests do not establish capture
sensitivity or mixed-infection assembly performance.

| Component | Pinned source |
| --- | --- |
| nf-core SPAdes module | `7856059a332d5d79c7de61221c88f2fb1efae1f4` |
| SPAdes 3.15.5 | `quay.io/biocontainers/shovill:1.4.2--hdfd78af_1` |
| SPAdes 4.3.0 | `community.wave.seqera.io/library/spades:4.3.0--ca99aa8b3ff910f5` |
| 4.3.0 container digest | `sha256:2fde7fe8fcfda986e53a5b4f27e34149f4aec6b1ba91e88a1b03896bf40475b9` |

The existing matched 3.15.5 CHIR_019C assembly was reused; all other assemblies
were run for this comparison. Container digests, read/contig hashes, settings and
reference provenance are in `results/spades_version_benchmark/benchmark.json`.
The comparison genomes come from the previous pipeline outputs and are not
independent truth sets. The benchmark trimming differs from the production
Trimmomatic branch.

## Draft assemblies

| Sample | Version | Total contigs | Contigs >=500 bp | N50 (bp) | Comparison bases represented |
| --- | --- | ---: | ---: | ---: | ---: |
| CHIR_019C | 3.15.5 | 14 | 3 | 668,635 | 1,042,967 |
| CHIR_019C | 4.3.0 | 13 | 3 | 668,635 | 1,042,967 |
| CHIR_019SPNT | 3.15.5 | 106 | 39 | 80,181 | 1,037,741 |
| CHIR_019SPNT | 4.3.0 | 96 | 33 | 84,165 | 1,032,711 |

CHIR_019C's major contigs and constructed hybrid-reference DNA were identical.
CHIR_019SPNT's 4.3.0 draft represented less sequence, including fewer primary
placements of the duplicated rRNA regions. Draft contiguity and primary alignment
representation therefore did not determine the upgrade decision.

## Final read-polished genomes

Both arms used the same oriented selected reference per sample, production gapped
hybrid construction, original trimmed reads, Picard duplicate removal, real
haploid GATK 4.6.1.0, the production variant filters, minimum depth 5, default
repeat-aware gap filling and normalization to NC_000117.1. No read subsampling
was performed. Four real polishing branches were run; these did not use a caller
stand-in.

| Sample | Genome length (bp) | Ns with 3.15.5 | Ns with 4.3.0 | Called-block N50, both (bp) | rRNA features >=99% called, both |
| --- | ---: | ---: | ---: | ---: | ---: |
| CHIR_019C | 1,048,589 | 213 | 213 | 208,094 | 6/6 |
| CHIR_019SPNT | 1,042,783 | 1,485 | 1,486 | 14,318 | 4/6 |

CHIR_019C's complete polished sequences, including masking, were identical.
CHIR_019SPNT differed at five reference-normalized consensus positions:
4.3.0 recovered bases at 780137 and 780200, and masked bases at 857182, 879228
and 881405 that 3.15.5 called. Jointly called bases agreed. Both arms had the same
26 known-base substitutions against the previous comparison genome; these
differences do not establish errors because trimming and earlier run settings
are different. The two incompletely callable rRNA features remain unresolved in
both arms. Gap-filled shared sequence does not prove biological repeat copy number.

**Decision: use the maintained nf-core SPAdes 4.3.0 container by default.**
Final-genome behavior is essentially equivalent on these two libraries; there is
no demonstrated completeness improvement. The 3.15.5 image remains selectable
through `--spades_container` for additional validation or comparison.

## Reproduction

Run from the repository root with Docker available and minimap2 on PATH:

```bash
python3 tests/benchmark_spades_versions.py \
  --samples CHIR_019C CHIR_019SPNT \
  --reads-dir /path/to/CtGAP_output \
  --existing-results /path/to/test_out_1 \
  --workdir /path/to/spades_benchmark

nextflow run tests/spades_polishing_compare.nf \
  -c tests/spades_polishing_compare.config -profile docker \
  --benchmark_input /path/to/spades_benchmark/polishing.samples.csv \
  --outdir results/spades_version_benchmark/polishing \
  -w /path/to/polishing_work -resume
```

The assembly driver expects `<sample>/trim/<sample>_trim_R{1,2}.fastq.gz` and
the existing oriented-reference outputs. Existing completed assemblies are
reused; incomplete directories are not overwritten. To reuse the original
CHIR_019C baseline, supply `--legacy-chir019c /path/to/baseline` only when it used
the same reads and settings.

Use `tests/compare_polished_consensus.py --baseline ... --candidate ...
--candidate-label spades_4.3.0 --reference ... --annotation ... --outdir ...`
to analyze each pair. The current validated results are in
`results/spades_version_benchmark/final_comparison.tsv`, with per-sample JSON,
FASTA, variant/mask outputs, orientation metadata and direct pairwise differences.

The nf-core input adapter was also tested with distinct synthetic genomes in all
four layouts: paired, single, paired plus merged, and fully merged. The actual
4.3.0 container recovered each genome, and a successful assembler exit without
contigs was verified to stop the workflow. Native hybrid integration passed with
the explicitly labeled caller stand-in. The module patch passed nf-core 4.2.2's
validity and reverse-application checks.
