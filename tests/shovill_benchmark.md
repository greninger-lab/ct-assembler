# CHIR_019C full Shovill benchmark

This experiment compares direct SPAdes with full Shovill 1.4.2, including Lighter,
FLASH and Pilon. Both use the same CtGAP fastp-trimmed paired reads, the same pinned
container/SPAdes version, four CPUs and an 8 GB assembler memory setting. These
are different trimming outputs from the production Trimmomatic branch. One
sample cannot establish performance across the entire sample set.

Container: `quay.io/biocontainers/shovill:1.4.2--hdfd78af_1`

Digest: `sha256:d44355aafd0839398e662013b9af079b53a533d07022ff8c3aa5fa7b55e0d0de`

Inside the container, with reads mounted at `/reads` and an empty output directory
mounted at `/benchmark`, run:

```bash
cd /benchmark
spades.py --only-assembler \
  -1 /reads/CHIR_019C_trim_R1.fastq.gz -2 /reads/CHIR_019C_trim_R2.fastq.gz \
  -t 4 -m 8 -o baseline
shovill \
  --R1 /reads/CHIR_019C_trim_R1.fastq.gz --R2 /reads/CHIR_019C_trim_R2.fastq.gz \
  --gsize 1040000 --depth 200 --cpus 4 --ram 8 --minlen 500 --mincov 2 \
  --keepfiles --outdir shovill
```

The Docker VM must provide more than Shovill's 8 GB minimum. No Shovill scripts
or minimum-memory checks were modified. Pilon reported zero corrected bases.

De novo measurements are in `results/shovill_benchmark/CHIR_019C/benchmark.tsv`.
Shovill reduced total contigs from 14 to 2 and raised N50 from 668,635 to 690,422 bp,
but represented 304 fewer bases of the existing comparison genome. Both contig
sets represented three of six annotated rRNA features. Four Shovill substitutions
had strong read support for the baseline allele; the final polishing comparison
checks whether the production consensus stage repairs them.

Both contig sets were grafted onto the same selected `NZ_CP166116.1` chromosome
with the production hybrid-reference helper and thresholds. The prepared inputs
and their hashes are saved under `results/shovill_consensus_benchmark/inputs/`.
The two branches then use the production `READ_CONSENSUS` workflow with real
haploid GATK 4.6.1.0, duplicate removal, original trimmed reads, no subsampling,
minimum depth 5, MAPQ/base quality 20, variant quality 30, allele fraction 0.8,
and default repeat-aware gap filling. Final coordinate normalization is validated
separately by the production orientation integration test.

To rerun polishing from the saved inputs, run from the repository root, supplying
the directory containing the original paired reads:

```bash
nextflow run tests/shovill_consensus_compare.nf \
  -c tests/shovill_consensus_compare.config -profile docker \
  --benchmark_inputs "$PWD/results/shovill_consensus_benchmark/inputs" \
  --benchmark_contigs "$PWD/results/shovill_consensus_benchmark/inputs" \
  --benchmark_reads /path/to/CHIR_019C/trim \
  --outdir results/shovill_consensus_benchmark \
  -w /path/to/benchmark_work -resume
```

To measure polished genomes against the existing consensus and its annotation:

```bash
python3 tests/compare_polished_consensus.py \
  --baseline results/shovill_consensus_benchmark/consensus/baseline_CHIR_019C.consensus.fa \
  --shovill results/shovill_consensus_benchmark/consensus/shovill_CHIR_019C.consensus.fa \
  --reference /path/to/test_out_1/consensus/CHIR_019C.consensus.fa \
  --annotation /path/to/test_out_1/annotation/CHIR_019C/CHIR_019C.gff3 \
  --outdir results/shovill_consensus_benchmark/comparison
```

This analysis requires minimap2 on PATH. FASTA called-base counts and called-block
N50 are independent of alignment; comparison coverage and rRNA measurements
include only called query bases in qualifying alignments. The existing genome is
a comparison sequence, not an independent truth set. Alignment representation
does not prove biological repeat copy number or circular completeness.

## Final polished-genome result

| Metric | Direct SPAdes | Full Shovill |
| --- | ---: | ---: |
| Length (bp) | 1,048,589 | 1,048,589 |
| Called A/C/G/T bases | 1,048,376 | 1,048,378 |
| Masked Ns | 213 | 211 |
| Called-block N50 (bp) | 208,094 | 225,061 |
| rRNA features fully represented with called bases | 6/6 | 6/6 |
| Known substitutions against the comparison genome | 0 | 0 |

The two polished sequences differ at six positions, all involving masking:
Shovill gains four called bases and loses two, for a net gain of two bases.
Their jointly called bases agree. Real GATK repaired all four Shovill contig
substitutions. Both recover the six rRNA features after read-supported gap filling.

**Decision: retain direct SPAdes as the production assembler.** Shovill improves
contig counts and N50 but produces essentially the same final genome on this
sample. Two additional called bases, with two others lost, do not establish a
clear benefit from switching the production method. No full Shovill backend is
enabled. Benchmark genomes, masks, comparison PAFs, TSV/JSON metrics and direct
pairwise differences remain in `results/shovill_consensus_benchmark/` for review.
