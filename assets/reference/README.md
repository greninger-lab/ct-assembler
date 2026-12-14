# Default reference

`NC_000117.1.fasta` contains this NCBI RefSeq record, downloaded on 2026-12-01:

| Accession | Sequence | Length |
| --- | --- | --- |
| [NC_000117.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_000117.1) | *Chlamydia trachomatis* D/UW-3/CX chromosome | 1,042,519 bp |

Source: NCBI EFetch, `db=nuccore&id=NC_000117.1&rettype=fasta&retmode=text`. The original FASTA identifier and description are retained. Indexes are generated at runtime.

NC_000117.1 is the common variant reference and the fallback for low-evidence chromosome selection. NC_001372.1 (pCHL1) belongs to isolate G0/86; the separate plasmid branch selects its own reference from the panel below. No Treponema-specific masks or annotations are applied.

## Curated RefSeq chromosome panel

`ct_refseq_high_confidence.fasta.gz` is the default chromosome panel: **88 complete, unambiguous chromosomes**, curated on **2026-12-07** from the 2026-12-02 download. Every retained reference has official NCBI Assembly status **Complete Genome**, Ct species taxid 813, latest RefSeq status, no exclusion/anomaly flags, length >=500 kb and only A/C/G/T bases. Exact original-sequence duplicates are collapsed. Original accession versions, bases, origins and descriptions are preserved. NC_000117.1 remains identical to the common variant reference.

The curated manifest records retained/excluded dispositions for all 144 source chromosomes, sequence checksums and Assembly QC. The provenance JSON archives Nuccore and Assembly metadata, download and curation dates, the source-snapshot checksums and the output file checksums. The 88-reference filter describes sequence/metadata quality; it does not independently establish every reference's base accuracy.

The original `ct_refseq_chromosomes.*` snapshot is retained: 144 title-selected chromosome records from 151 matching Nuccore records (four RNA records excluded and three exact duplicates collapsed). The audit found 116 Complete Genome and 28 chromosome-level assemblies; 56 of the 144 references contain ambiguity. This historical panel can still be selected explicitly with `--chromosome_panel assets/reference/ct_refseq_chromosomes.fasta.gz`.

The downloader first finds candidate RefSeq sequence records using:

```text
txid813[Organism:exp] AND srcdb_refseq[PROP] AND ("complete genome"[Title] OR "complete sequence"[Title]) NOT plasmid[Title]
```

It then checks each record's linked Assembly and actual base content using the strict criteria above; titles alone are insufficient. Missing Assembly metadata excludes a record, and ambiguous/pooled associations or missing linked summaries stop the update. A replacement is rejected unless NC_000117.1 passes curation and is retained. Plasmids remain in their separate panel.

Download a new snapshot to a review directory before replacing the default:

```bash
python3 bin/update_ct_refseq_panel.py --outdir /path/to/new-panel
python3 tests/test_ct_refseq_panel.py
python3 tests/test_hybrid_reference.py
```

Use `--chromosome_panel /path/to/new-panel/ct_refseq_high_confidence.fasta.gz` after review. Offline rebuilding accepts `--input-fasta` (plain or gzipped), `--summary-json`, `--search-json`, `--assembly-links-json` and `--assembly-summary-json`. The updater uses Python's standard library and the shared NCBI request helper. Preserve metadata snapshots and update documented counts/dates after refreshing. See the [reference quality audit](../../results/reference_quality_audit/README.md) for individual reference QC and historical selection issues.

## Nonredundant NCBI plasmid panel

`ct_plasmids_ncbi_unique.fasta` is the default panel, downloaded on **2026-12-02**. It replaces the supplied `20_Ct_plasmids.fasta` and contains **33 unique complete plasmid sequences** with accession-version identifiers and original NCBI descriptions. Sequences and origins remain exactly as deposited in NCBI; the selected reference receives a `plasmid_` prefix at runtime.

The NCBI nuccore ESearch query was:

```text
txid813[Organism:exp] AND plasmid[Title] AND ("complete sequence"[Title] OR "complete genome"[Title])
```

All **135** matching records were fetched through EFetch with `rettype=gbwithparts&retmode=xml`, resolving linked RefSeq sequences. Curation validates the species name, completeness in the title, sequence length and unambiguous ACGT bases. Historical strain-specific descendant taxids are accepted. Of these records, **94** were exact duplicates after circular rotation and reverse-complement normalization; **8** contained ambiguous bases and were excluded. All source records, including excluded records, are archived.

Deduplication removes only exact sequence matches. SNPs, insertions and deletion variants remain distinct; the panel includes the 7,169 bp pSW2 deletion variant (NC_012630.1). Complete plasmids are treated as circular for deduplication even when a deposited record is annotated linear. Representatives prefer RefSeq (`NC_`/`NZ_`) accessions and then lexical accession-version order. Equivalent accessions are preserved in the manifest. A reference match is a sequence candidate, not a serovar assignment. This title-based query is a reproducible snapshot, rather than a guarantee that every deposited plasmid is included.

Companion files:

- `ct_plasmids_ncbi_unique.manifest.tsv`: one row for each of the 135 source records, with download date, accession-version, disposition, representative accession, exclusion reason, length, strain/isolate/plasmid metadata, taxid, original topology and sequence hashes.
- `ct_plasmids_ncbi_unique.provenance.json`: query, counts, selection rules, ESearch response and SHA256 checksums for the FASTA, manifest, source archive and curation script.
- `ct_plasmids_ncbi_unique.source.xml.gz`: full downloaded GenBank XML for offline auditing and rebuilding.

Refresh explicitly with Python 3.9 or newer; the analysis workflow does not download references automatically:

```bash
python3 bin/update_plasmid_panel.py
python3 tests/test_plasmid_panel.py
```

The refresh replaces the bundled panel and companion files only after successful download and curation. To review a new snapshot before replacing the default, use `--outdir /path/to/new-panel` and run with `--plasmid_panel /path/to/new-panel/ct_plasmids_ncbi_unique.fasta`. Save the existing snapshot before refreshing if it is needed for reproducibility. Update the counts/date in this documentation after a refresh.

An offline rebuild of the bundled snapshot can be made with:

```bash
python3 bin/update_plasmid_panel.py \
  --input-xml assets/reference/ct_plasmids_ncbi_unique.source.xml.gz \
  --download-date 2026-12-02 --outdir /tmp/ct-plasmid-rebuild
```

This reconstructs identical FASTA and manifest contents. Pass `--search-json` with the archived `esearch_response` object to also reproduce the provenance JSON exactly.

