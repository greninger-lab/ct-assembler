# ct-assembler

A Nextflow pipeline for assembling, annotating and typing *Chlamydia trachomatis* from Illumina short reads. It builds a sample-specific chromosome consensus from de novo contigs and a matched RefSeq template, recovers plasmids separately, and calls read-supported variants against **NC_000117.1 (D/UW-3/CX)** for comparisons between samples.

## Workflow

1. **Filter and trim reads.** Kraken2 removes reads classified against a human-only database; Trimmomatic trims the retained reads. A second Kraken2 classification extracts taxid **813**, its descendants and, by default, its ancestors for de novo assembly.
2. **Select and assemble.** Mash selects a qualifying chromosome from the curated RefSeq panel using the extracted reads. SPAdes **4.3.0** assembles these reads with `--only-assembler`. Optional Unicycler uses the same downstream workflow.
3. **Build the hybrid reference.** minimap2 `asm20` aligns contigs to the selected chromosome. Supported contig sequence replaces mapped template positions, including accepted insertions/deletions. Divergent intervals require reliable anchors and competitive read validation. Template sequence fills remaining gaps and conflicts.
4. **Generate the chromosome consensus.** Host-filtered, trimmed reads map to the hybrid reference with Bowtie2. Duplicate removal precedes optional subsampling, haploid GATK calling and bcftools consensus generation. Confidence/depth masks, read-supported repeat rescue, accepted-deletion handling and rotated-boundary recovery determine which positions can be called. The final chromosome is oriented to NC_000117.1's homologous origin and strand.
5. **Recover plasmids.** The broader host-filtered, trimmed reads screen a separate plasmid panel. Original and rotated mapping views provide depth-masked plasmid consensus sequences and detection evidence. This read set is not chromosome-subsampled.
6. **Call common-reference variants.** An independent mapping branch uses NC_000117.1 and haploid GATK or optional GPU Parabricks. These VCF coordinates are shared across samples; hybrid-polishing VCFs use each sample's assembly template.
7. **Annotate, type and report.** Bakta annotates eligible consensuses. Independent analyses assign *ompA* genovar, chromosome/plasmid MLST and closest-genome matches, and screen intermediate alleles. Outputs include separate chromosome/plasmid annotations and matching BAMs, sample PDFs and a final summary TSV.

Here, **hybrid** means combining de novo contigs with a reference template; the pipeline supplies short reads only.

## Run

Install **Nextflow ≥24.10**, a compatible Java runtime and Docker. Singularity and Apptainer profiles are also available. Container images are pinned; Conda execution is not supported.

After configuring database mounts, run the published GitHub pipeline from your analysis directory. Nextflow downloads and caches the repository:

```bash
nextflow run greninger-lab/ct-assembler -r main --indir /path/to/fastqs --outdir results -profile docker
# Or use a samplesheet:
nextflow run greninger-lab/ct-assembler -r main --input_csv samplesheet.csv --outdir results -profile docker
```

`-r main` selects the current development branch; use a commit or release tag for a fixed revision. To run edited local code instead, use `nextflow run .` from the checkout root (or supply the checkout path).

For AWS Batch, `docker_batch` loads `~/.nextflow/configs/batch.config`, which supplies the queue, AWS settings, work directory and container mounts. `--labName` defaults to `greninger`.

```bash
nextflow run greninger-lab/ct-assembler -r main --input_csv samplesheet.csv --outdir results -profile docker_batch
# Optional GPU caller for the common-reference branch:
nextflow run greninger-lab/ct-assembler -r main --input_csv samplesheet.csv --outdir results -profile docker_batch,parabricks
```

CPU GATK is the default. The `parabricks` profile selects Parabricks **4.8.0-1**; in hybrid mode, chromosome polishing still uses CPU GATK. GPU tasks request one GPU, eight CPUs and 64 GB by default, configurable through `--parabricks_gpus`, `--parabricks_cpus` and `--parabricks_memory`. The shared Batch configuration selects the GPU queue; no queue or instance type is hard-coded here. Local GPU execution uses `-profile docker,parabricks` and requires a compatible NVIDIA runtime.

To resume, repeat your command with **`-resume`** and the same work directory. Completed compatible tasks are reused; changed tasks and their dependants regenerate. Changing only the output directory does not replace the work cache.

## Inputs

**Directory mode:** `--indir` discovers nonrecursive paired `.fastq.gz` files ending in `_R1`/`_R2` or `_1`/`_2`, optionally followed by `_001`. Mate suffixes are removed from sample IDs. Default name truncation retains the Illumina sample identifier: `CHIR-018C_S84_L001_R1_001.fastq.gz` becomes `CHIR-018C_S84`. Lane and subsequent suffixes are removed; libraries such as `CHIR_019C_S29` and `CHIR_019C_S55` remain distinct. Hyphens and underscores are preserved; `--truncate_sample_names false` preserves `CHIR-018C_S84_L001`. Missing mates and duplicate IDs are rejected. Multiple lanes with the same sample identifier still collide: combine lanes beforehand or preserve lane-specific IDs. Supply `--indir` or `--input_csv` explicitly for repository runs; the fallback `../fastq` is relative to the pipeline checkout, not your analysis directory.

**CSV mode:** `--input_csv` takes precedence over `--indir`; `--input` is a CSV alias. Use one row per sample with these required columns:

```csv
sample,fastq_1,fastq_2
sample1,reads/sample1_R1.fastq.gz,reads/sample1_R2.fastq.gz
sample2,reads/sample2.fastq.gz,
```

Leave `fastq_2` empty for single-end reads. CSV accepts `.fastq` or `.fq`, plain or gzipped, and preserves supplied sample IDs. Relative read paths resolve against the CSV directory; absolute paths and supported storage URLs are accepted. IDs must start with a letter or number and contain only letters, numbers, underscores, dots or hyphens.

## References and databases

The bundled defaults are **88 complete, unambiguous RefSeq chromosomes**, **33 nonredundant accession-labeled NCBI plasmids**, and the common reference **NC_000117.1**. Override them with `--chromosome_panel`, `--plasmid_panel` and `--fasta`. `--orientation_reference` independently controls the chromosome origin/strand. Keep the common reference chromosome-only when separate plasmid recovery is enabled. Reference snapshots, manifests and refresh instructions are described in [assets/reference/README.md](assets/reference/README.md).

Bakta and PubMLST default to this dedicated container-mounted resource directory:

```text
/mnt/s3/dlmp-research/labs/greninger/greninger-lab-file-share/refs/ct-assembler/resources
```

| Resource | Default location |
| --- | --- |
| Bakta database | `<resources_base>/bakta/6.0-light/db-light` |
| Chromosome MLST databases | `<resources_base>/pubmlst/2026-12-09-authenticated/{chlamydiales,c.trachomatis}` |
| Plasmid MLST database | `<mlst_db>/plasmid` |
| Human-only Kraken2 database | Shared `refs/Kraken2_human/k2_human/` |
| Standard Kraken2 database | Shared `refs/Kraken2_standard_16GB/k2_standard_16gb_20240904/` |
| Curated ompA panel | Bundled `assets/typing/` |

`--resources_base` determines the Bakta/PubMLST defaults at startup. Individual overrides are `--bakta_db`, `--mlst_db`, `--plasmid_mlst_db`, `--kraken_host_db_mount` and `--kraken_standard_db_mount`. These database locations are **values resolved inside task containers**, not files staged by Nextflow. The launcher need not see the Batch mount. The bundled/custom `--ompa_db` directory is staged normally.

For local Docker, copy the databases locally and mount them explicitly. For example, save this as `local.config`, replacing the host paths:

```groovy
params {
    resources_base = '/ct-resources'
    kraken_host_db_mount = '/kraken-human'
    kraken_standard_db_mount = '/kraken-standard'
}
docker.runOptions = '-v /absolute/path/resources:/ct-resources:ro -v /absolute/path/human-db:/kraken-human:ro -v /absolute/path/standard-db:/kraken-standard:ro'
```

Run with `-c local.config -profile docker`. The standard Kraken2 classifier requests up to **24 GB**, bounded by `--max_memory`; the execution host must have sufficient RAM. Smaller local environments need an appropriate smaller database or already filtered reads with the relevant skip options.

Database preparation is explicit and never runs automatically during analysis:

```bash
python3 bin/update_databases.py --outdir /path/to/resources --cache /path/to/download-cache \
  --kind all --pubmlst-api-key-file ~/.config/ct-assembler/pubmlst_api_key
```

The updater requires Python 3.9+, curl and Docker. Omit the key option for public access; public snapshots may omit newer submissions and record that restriction. Credentials remain in the local key file, not pipeline configuration. Complete snapshots are not overwritten. Select a refreshed PubMLST snapshot with `--mlst_db`; override `--bakta_db` if its location changes. The default Bakta **1.12.2** uses the compatible schema-6.0 light database, including AMRFinderPlus data. `pipeline_info/database_provenance.json` records validated mounted versions and hashes.

## Main options

Run `nextflow run greninger-lab/ct-assembler -r main --help` for additional controls. These defaults are shared by capture and culture libraries; there is no automatic library-type classification.

| Parameter | Default | Purpose |
| --- | --- | --- |
| `--assembly_method` | `hybrid` | `reference` skips de novo assembly/reference selection and uses `--fasta` directly |
| `--denovo_assembler` | `spades` | Alternative: `unicycler` (normal mode, depth filter disabled) |
| `--reference_read_source` | `target` | Use extracted reads for reference selection; alternative: `host_filtered` |
| `--hybrid_alignment_preset` | `asm20` | Contig alignment; alternatives: `asm10`, `asm5` |
| `--max_reads` | `4000000` | Approximate mapped-primary-read cap after duplicate removal; `0` disables it |
| `--subsample_seed` | `42` | Reproducible, template-aware sampling |
| `--min_depth` / `--variant_af` | `5` / `0.6` | Consensus depth and allele-fraction thresholds |
| `--min_base_quality` / `--min_mapping_quality` | `20` / `20` | Read evidence filters |
| `--min_variant_quality` / `--consensus_min_gq` | `30` / `20` | Variant QUAL and chromosome genotype-quality thresholds |
| `--plasmid_min_reads` / `--plasmid_min_breadth` | `20` / `0.90` | Plasmid detection read-count and coverage-breadth thresholds |
| `--kraken_taxid` / `--kraken_include_parents` | `813` / `true` | Target extraction; descendants are always included |
| `--annotation_min_coverage` | `90` | Minimum chromosome called-bases/reference-length percentage for annotation |
| `--min_final_called_fraction` | `0.8` | Minimum called fraction for report QC PASS |
| `--max_cpus` / `--max_memory` | `8` / `32.GB` | Ordinary task resource caps; Parabricks has separate resource settings |

Read caps and counts treat paired mates as individual reads, not pairs; subsampling preserves templates and is approximate.

Duplicate removal, trimming, host removal and taxon extraction are enabled. Disable them with `--skip_dedup`, `--skip_trimming`, `--skip_host_removal` or `--skip_taxon_extraction`. Ancestor extraction preserves conserved reads but can also admit broadly classified unrelated reads; `--kraken_include_parents false` retains species/descendants only. The human-removal step requires a **human-only** database: substituting a microbial standard database would discard target reads.

Plasmid recovery, annotation, chromosome MLST, plasmid MLST, ompA typing, closest-genome comparison and mixed screening are enabled independently. Their controls are `--skip_plasmid_detection`, `--annotation_enabled`, `--mlst_enabled`, `--plasmid_mlst_enabled`, `--ompa_typing_enabled`, `--ct_typing_enabled` and `--mixed_detection_enabled`. For enabled flags, pass `false` to disable. `--typing_enabled` is a deprecated MLST alias.

Hybrid divergent rescue, gap filling, reference/tandem-repeat rescue, confidence checking, accepted-deletion resolution, circular recovery and orientation are enabled. To disable a stage, pass `false` to `--hybrid_divergent_rescue`, `--gap_filling_enabled`, `--gap_fill_reference_repeats`, `--gap_fill_tandem_repeats`, `--consensus_confidence_enabled`, `--consensus_resolve_deletions`, `--consensus_circular_recovery` or `--orient_consensus`. Optional assembly-only Lighter/FLASH preprocessing (`--assembly_read_correction`, `--assembly_read_merging`) defaults to false; it does not alter the reads used for polishing.

## Consensus and QC interpretation

The final consensus applies accepted haploid variants to the hybrid template and masks uncertain positions as **N**. Ordinary retained reference bases require genotype confidence, sufficient depth and dominant read support. The default minimum depth is **5** and allele fraction **60%**. Repeat rescue has its own **90%** supporting-fraction threshold and permits collective low-MAPQ evidence only at validated equivalent repeat positions; it cannot establish copy-specific alleles or repeat copy number.

Within **10 bp** of an accepted indel, caller confidence protects against misleading raw pileups. An opposing base overrides that protection only with at least `max(90%, variant_af)` support, at least `min_depth` observations, two observations on each strand, and no more than the complementary fraction of indel observations. The template base then becomes N, not a replacement allele. Rejections are recorded in `assembly/confidence/` as `INDEL_FLANK_ALLELE_CONFLICT`.

Rotated-boundary recovery tests masked bases near the artificial chromosome origin using retained templates and recovered mates. Accepted-deletion resolution removes inappropriate low-depth masks inside supported deletion cores. Orientation preserves sequence and masks; it does not establish a finished circular genome or identical coordinates after indels. Zero-coverage sequence stays masked, and unresolved repeat/strand calls need separate validation. Bakta annotates this consensus without changing its bases.

Recognized sparse-read SPAdes failures or successful runs with no contigs continue through a reference-only template, with explicit assembly status. Zero extracted reads skip assembly and remain in reporting. Unexpected assembler/container/input failures remain fatal; samples are not silently discarded.

`qc_status` uses **called A/C/G/T bases divided by assembly-reference length**, not the 60% allele threshold. It is `PASS` at ≥80%, `LOW_CALLED_FRACTION` below that, `NO_CALLED_SEQUENCE` with no called bases, or `NOT_COMPLETED` when required results are missing. PASS does not imply a finished genome. Annotation has a separate 90% eligibility threshold. `n_bases` counts Ns in the final chromosome; `called_block_n50` measures uninterrupted A/C/G/T runs. Decimal table values display two places, while JSON retains full precision.

## Typing and plasmid interpretation

- **ompA genovar:** the curated full-CDS method locates the locus with BLAT, compares complete gene sequences and independently verifies diagnostic positions against the broader host-filtered reads. Defaults include ≥95% called locus, ≥99% identity and ≥80% read support. `genotype` mirrors the verified `ompa_genovar`; a candidate, divergent/recombinant status or no-call is not an assigned genovar. This method remains experimental and may report novel/divergent loci without a label.
- **Chromosome MLST:** PubMLST Chlamydiales scheme **1** and *C. trachomatis* scheme **38** are separate analyses. ST assignment requires a complete, registered allele profile with a unique match; partial, novel and ambiguous results are explicit.
- **Plasmid MLST:** PubMLST scheme **40**, **CHLAM0895–CHLAM0902**, reports a plasmid ST from eight exact, unambiguous alleles and a unique registered profile, with adequate detection. It is independent of chromosome MLST and ompA. Panel reference labels are not plasmid sequence types or serovars.
- **Closest-genome comparison:** Mash and fastANI compare the consensus against the chromosome panel. The closest reference is a sequence match, not independent confirmation of strain identity.
- **Mixed alleles:** a separate diploid bcftools screen uses the final common-reference BAM. Defaults require depth ≥10, an alternate fraction of 15–85% and at least two alternate observations per strand; more than 50 qualifying alleles produces a mixed-strain warning. This is screening evidence, not confirmation of a mixed infection or reconstruction of minority genomes.

Plasmid **detection** and panel **identification** are separate. `AMBIGUOUS_WITHIN_PANEL` means the callable sequence cannot distinguish compatible references; it can coexist with detection and an assigned plasmid ST. Detection uses count/breadth thresholds, and origin-crossing reads provide additional evidence. A negative result under inadequate coverage does not establish plasmid absence. Consult the plasmid consensus, coverage, compatible candidates and typing status together.

## Outputs

Outputs share functional directories; sample IDs distinguish filenames. No per-sample result folders are created. Existing output folders are not reorganized automatically.

| Location | Main contents |
| --- | --- |
| `ct_assembler_summary.tsv` | One row per input sample containing the PDF-report fields, including QC, Ns, coverage, variants, assembly, typing, plasmid and annotation results |
| `reports/` | `<sample>_ct_assembler_report.pdf`, sample JSONs, detailed all-sample TSV/CSV and read/typing/plasmid/mixed summaries |
| `consensus/` | Final `<sample>.consensus.fa` chromosome and orientation metadata |
| `annotation/chromosome/` | `<sample>.chromosome.{fna,gbff,gff3}` and matching `.annotation.bam`/BAI |
| `annotation/plasmid/` | Separate plasmid FASTA, GenBank, GFF3 and matching annotation BAM/BAI, when eligible |
| `bam/`, `variants/`, `qc/` | Common-reference BAMs, VCFs, callability masks and read/mapping QC |
| `assembly/` | Selected/normalized reference, contigs and SPAdes scaffolds when produced, hybrid template/segments, polishing BAMs/VCFs, confidence masks and recovery evidence |
| `plasmid/` | Plasmid detection/identification, consensus, original/rotated mapping evidence and MLST results |
| `typing/`, `mixed_detection/` | Detailed typing and intermediate-allele evidence |
| `reads/ct/` | Extracted FASTQs used for assembly |
| `reference/`, `pipeline_info/` | Common reference, database provenance and Nextflow execution report/trace/timeline |

**For Geneious, use each chromosome or plasmid's `.fna`/`.gbff` with its corresponding annotation BAM.** Annotation sequence IDs use the sample name and `<sample>_plasmid` (numbered for multiple sequences). Chromosome annotation reads come from the final duplicate-filtered/subsampled assembly BAM; plasmid reads come from both dedicated, uncapped mapping views. They are remapped jointly to Bakta's exported FASTA and split into separate chromosome/plasmid exports. Combined annotations/BAMs remain work intermediates.

BAMs under `assembly/bam/` and polishing VCFs/masks use hybrid-template coordinates before consensus indels and final orientation. `bam/` and the main `variants/` use NC_000117.1 by default. Plasmid original/rotated BAMs use their respective reference views; neither alone contains every observation used by the final plasmid consensus. An empty VCF at an uncallable position means missing evidence, not an established reference genotype.

With default circular recovery, the final chromosome template-coordinate mask is `assembly/circular_recovery/<sample>.circular_mask.bed`; earlier confidence and gap-fill masks remain for auditing. In reference mode, assembly mapping outputs use the top-level `bam/`, `variants/` and `qc/` directories. The report's SNP/indel counts describe the common-reference VCF, not differences from a sample's published genome.

## Current RefSeq comparison

The completed **42-sample v3.28.0 run (December 2026)** contains **5,751 chromosome Ns**, versus **5,062** in the linked published sequences, and **95 A/C/G/T SNP disagreements**. Most disagreements are read-supported: 87/95 have ≥80% support in the retained assembly BAMs. The remaining uncertainty is concentrated in repeat placement, indel context and strand-limited evidence. These are disagreements, not 95 demonstrated pipeline errors. Twenty-one comparison chromosomes are represented in the curated reference panel, so this cohort is not an independent test of performance on more diverse clinical samples. Broader validation remains needed; the current results do not justify broad additional masking or changing the 60% default.

## nf-core module maintenance

This is a custom pipeline using nf-core modules. Module installation needs `.nf-core.yml`, `modules.json` and `modules/nf-core/`; the full nf-core template scaffold is unnecessary. Keep module metadata, local patches and upstream tests with the pinned modules. Retained YAML environment files are module-management metadata, not Conda execution support. Runtime code is in `main.nf`, `nextflow.config`, `conf/`, `workflows/`, `modules/local/`, `bin/` and the bundled assets.

```bash
uv tool install nf-core
nf-core modules install samtools/flagstat
```

Installation adds module files and updates the manifest; include and configure a module in the workflow before it executes. Use `nf-core modules update <module>` or `nf-core modules remove <module>` to maintain it.
