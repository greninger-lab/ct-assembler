# Unicycler comparison

The optional `--denovo_assembler unicycler` route uses the pinned nf-core
Unicycler module, then the existing minimap2 contig grafting, haploid read
polishing, repeat-aware gap filling and NC_000117.1 orientation stages.
SPAdes remains the default.

## Results: supplied three-sample run

The optional route completed successfully for all three samples. It did not
show a validated final-consensus improvement, so SPAdes remains the default.
The [saved metrics](../results/unicycler_benchmark/comparison.tsv),
[detailed comparison](../results/unicycler_benchmark/comparison.json) and
[matched consensuses](../results/unicycler_benchmark/consensus/) retain the
results. These are newly polished arms, not the untouched original consensuses.

| Sample | SPAdes contigs | Unicycler contigs | SPAdes masked N bases | Unicycler masked N bases | SPAdes rRNA bases called | Unicycler rRNA bases called |
|---|---:|---:|---:|---:|---:|---:|
| CHIR_019 | 1,063 | 20 | 1,016,403 | 1,016,452 | Not annotated | Not annotated |
| CHIR_019C | 43 | 8 | 282 | 289 | 99.33% | 99.25% |
| CHIR_019SPNT | 250 | 172 | 1,053 | 3,876 | 96.12% | 64.99% |

Unicycler contig N50 (contigs >=500 bp) was 1,252, 321,981 and 17,754 bp
for CHIR_019, CHIR_019C and CHIR_019SPNT, respectively; SPAdes values were
767, 1,045,740 and 124,938 bp. Lower total contig counts did not translate to
better chromosome representation. Unicycler took 12m13s, 29m58s and 15m41s,
respectively, on four CPUs; these timings are not matched-resource SPAdes
speed comparisons.

CHIR_019 remains about 97.5% masked in both arms. Only 648 positions met this
comparison's alignment criteria, so its zero observed SNP differences must
not be read as agreement across the usable sequence.

CHIR_019SPNT has 20 jointly called SNP differences. The
[read-support audit](../results/unicycler_benchmark/read_support.json) found
competing alleles at approximately 35-65% frequency and depths 11-29 in the
quality-filtered mappings. These are consistent with mixed-strain evidence and
ambiguous haploid allele choices, not a demonstrated accuracy gain. Its two
16S features declined from about 95% called to 41%, and its two 23S features
from about 96% to 76%. The two small 5S features pass the 99% threshold in both
arms, explaining why the simple feature pass count hides this loss.

CHIR_019C has no jointly called SNP substitutions over the suitable aligned
positions, but Unicycler retains an extra 306 bp at baseline offset 537805.
This is selected-reference sequence retained in a 446-bp contig gap; SPAdes
grafts a contig-supported deletion. The extra segment contains two 153-bp
near-repeats (98.69% identity). Quality-filtered candidate depth is 47 minimum
and 85.33 mean, compared with 158.52 in the adjacent flanks. The
[indel audit](../results/unicycler_benchmark/indel_audit.json) records this as
unresolved repeat-copy evidence; the extra 299 called bases after accounting
for masking are not a validated completeness gain.

CHIR_019SPNT also has short unmasked indel differences, the largest 52 bp;
their correctness remains unresolved. All alignment indel events are retained
in the detailed comparison. No independent reference truth, experimental
repeat validation or matched SPAdes 4.0.0 control was available.

## Reproduce

```bash
python3 tests/unicycler_compare.py \
  --source /Users/jfurlong/remove/raw_test_out_1 \
  --workdir /private/tmp/ct-unicycler-benchmark \
  --minimap2 /path/to/minimap2
```

Use `--reuse-assemblies` to retain completed Unicycler assemblies, and
`--reuse-polishing` to compare completed polished genomes. Nextflow resumes
polishing from a separate working directory to avoid sharing the active
assembly session. The source output directory is read-only throughout.

## Matched inputs and interpretation

The three samples are CHIR_019, CHIR_019C and CHIR_019SPNT. Both assembly routes
use the exported paired Ct-extracted FASTQs. SPAdes contigs are retained from
the supplied manual run; Unicycler assembles the same exported reads. Both
polishing arms use those Ct-extracted reads, as authorized by the user, because
the broader host-filtered trimmed polishing inputs were not retained.

Each sample uses its original selected and oriented RefSeq chromosome in both
arms. Polishing uses production Bowtie2 mapping, duplicate removal, haploid
CPU GATK, the configured depth mask (5), repeat-aware gap filling and common
reference orientation. No polishing read subsampling is performed.
Unicycler assembly uses 4 CPUs and 8 GB, normal bridging, relative-depth filter
0, and the tool's k-mer sweep. Polishing uses 2 CPUs and 4 GB. The original
SPAdes assembly logs record 4.3.0, 8 CPUs, 16 GB and `--only-assembler`.

Unicycler 0.5.1 bundles SPAdes 4.0.0; this is a comparison of complete assembly
workflows, not an isolated test of graph bridging or a matched SPAdes-version
experiment. Capture versus culture metadata remains unresolved. The supplied
manual consensuses and their Bakta rRNA annotations are comparison sequences,
not independent truth. rRNA representation does not prove copy number or
resolve copy-specific variants. Differences in newly polished SPAdes versus
the manual consensus reflect different polishing inputs and execution; they
must not be attributed to Unicycler.

`comparison.tsv` reports final called bases, masked bases, contig statistics,
reference representation and rRNA callability. `comparison.json` also records
jointly called substitutions between the two newly polished arms. Input
checksums are saved in `input_manifest.json`.

```bash
python3 tests/unicycler_read_support.py \
  --workdir /private/tmp/ct-unicycler-benchmark \
  --minimap2 /path/to/minimap2
```

This audits jointly called SNP differences with native samtools, translating
each consensus position to its own hybrid-reference BAM through gapped
alignments. It disables BAQ, requires mapping/base quality 20 and excludes flags
0xF04. `read_support.json` retains per-allele counts, depths and coordinates.
These are the existing mappings, so they remain subject to mapping bias and
mixed-strain haploid-call ambiguity. The alignment comparison assesses only
positions with suitable alignments; a low number of observed disagreements in
the largely masked CHIR_019 genome does not demonstrate agreement throughout
the called sequence.

## Module validation

The nf-core module is pinned at revision
`7b3452a23773f687ededb4befd037920e5a51341`, with a tracked local patch removing
Conda execution and version-topic coupling, adding bundled SPAdes provenance
and supporting paired, single and merged input layouts. The container is
`community.wave.seqera.io/library/unicycler:0.5.1--b9d21c454db1e56b`
(verified image digest
`sha256:4aa6c756dae8b86608a917e334f57bb77a6930e3ce5d93a9835ce550c18f7be5`).

Real synthetic assemblies passed for paired, single, paired-plus-merged with
shuffled file inputs, and fully merged libraries (`tests/unicycler_layouts.py`).
The hybrid-reference tests (9) and reporting tests (17) passed. A four-page
sample PDF with the new assembler row was rendered and visually inspected.
The coordinate audit tests (2) passed for insertions, deletions, reverse strand
and ambiguous placements.
