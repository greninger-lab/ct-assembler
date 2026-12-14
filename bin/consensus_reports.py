#!/usr/bin/env python3
"""Create sample-keyed reports for reference-guided consensus genomes."""

import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import re
from statistics import median
from xml.sax.saxutils import escape

FIELDS = '''sample genotype genotype_identity mlst_st mlst_chlamydiales_st assembly_method total_length num_contigs n50 gc_percent plasmid_status plasmid_length qc_status qc_reason raw_reads trimmed_reads scrubbed_reads analysis_reads denovo_status denovo_reason ref_guided_status ref_guided_reason ref_mapped_reads ref_reference ref_mean_depth ref_coverage_percent called_bases called_genome_percent n_bases n_percent called_block_n50 ref_callable_percent aligned_reads_before_dedup filtered_variants snps insertions deletions raw_q30_percent trimmed_q30_percent annotation_status annotation_cds annotation_trna annotation_rrna annotation_hypothetical annotation_pseudogene mixed_status mixed_sites mixed_mean_af genotype_status genotype_locus_coverage ct_typing_status ct_reference_candidate ct_ani ct_ani_aligned_fraction ct_mash_distance phylogeny_status'''.split()
FIELDS += '''variant_reference variant_caller assembly_reference selection_status selection_mash_distance selection_shared_hashes denovo_contigs denovo_length hybrid_status hybrid_contig_bases hybrid_reference_gap_bases hybrid_conflict_bases hybrid_inserted_bases hybrid_deleted_bases'''.split()
FIELDS += '''variant_mapped_reads variant_mean_depth variant_callable_percent variant_coverage_percent variant_status'''.split()
FIELDS += '''gap_fill_status gap_filled_bases gap_filled_repeat_bases gap_filled_reference_repeat_bases gap_fill_reference_repeat_candidates gap_filled_tandem_repeat_bases gap_fill_tandem_repeat_candidates gap_filled_unique_bases gap_fill_remaining_masked_bases'''.split()
FIELDS += '''consensus_confidence_status consensus_confidence_added_mask_bases consensus_confidence_final_mask_bases consensus_confidence_assessed_reference_bases consensus_confidence_repeat_rescued_bases_preserved consensus_confidence_min_gq consensus_confidence_min_fraction consensus_confidence_masked_low_gq consensus_confidence_masked_allele_conflict consensus_confidence_masked_insufficient_depth consensus_confidence_masked_missing_evidence consensus_confidence_masked_genotype_conflict consensus_confidence_masked_indel_evidence'''.split()
FIELDS += '''deletion_mask_status deletion_resolved_mask_bases deletion_resolved_variants circular_recovery_status circular_recovered_bases circular_recovery_candidates circular_recovered_confidence_bases circular_recovery_read_source'''.split()
FIELDS += '''assembly_read_correction assembly_read_merging assembly_input_read_pairs assembly_merged_pairs assembly_unmerged_pairs'''.split()
FIELDS += '''selection_query_source selection_best_candidate selection_best_distance selection_best_pvalue selection_best_shared_hashes selection_rejection_reasons selection_assembly_support selection_contig_supported_fraction'''.split()
FIELDS += '''orientation_status orientation_reference orientation_input_strand orientation_rotation orientation_reference_start orientation_alignment_fraction'''.split()
FIELDS += '''plasmid_identification_status plasmid_compatible_candidates plasmid_diagnostic_positions_callable plasmid_mapped_fragments plasmid_junction_reads plasmid_junction_fragments plasmid_circular_mapping'''.split()
PLASMID_MLST_FIELDS = '''plasmid_mlst_status plasmid_mlst_st plasmid_mlst_scheme plasmid_mlst_loci_exact plasmid_mlst_loci_complete plasmid_mlst_profile plasmid_mlst_database_version plasmid_mlst_database_sha256'''.split()
FIELDS += PLASMID_MLST_FIELDS
READ_FILTER_FIELDS = '''host_removal_status host_filtered_reads host_removed_reads taxon_extraction_status taxon_extraction_taxid taxon_extraction_include_parents assembly_input_reads scrubbed_reads'''.split()
FIELDS += [field for field in READ_FILTER_FIELDS if field not in FIELDS]
OMPA_FIELDS = '''ompa_typing_status ompa_genovar ompa_candidate_genovar ompa_reference_variant ompa_sequence_match ompa_best_references ompa_identity_percent ompa_callable_fraction ompa_locus_length ompa_diagnostic_sites ompa_diagnostic_sites_supported ompa_read_support_status ompa_informative_diagnostic_sites ompa_excluded_catalogue_sites ompa_locus_read_supported_fraction ompa_mixed_sites ompa_reference_review ompa_database_version ompa_database_sha256'''.split()
FIELDS += ['denovo_assembler']
MLST_FIELDS = 'mlst_status mlst_chlamydiales_status mlst_database_version mlst_database_sha256 mlst_chlamydiales_database_sha256'.split()
FIELDS += OMPA_FIELDS + MLST_FIELDS

# Format measurements at export only. Identifiers and integer counts must not
# be rounded merely because their text happens to look numeric.
DECIMAL_FIELDS = set('''genotype_identity genotype_locus_coverage gc_percent n_percent called_genome_percent
raw_q30_percent trimmed_q30_percent ref_mean_depth ref_coverage_percent ref_callable_percent
variant_mean_depth variant_callable_percent variant_coverage_percent
ct_ani ct_ani_aligned_fraction ct_mash_distance selection_mash_distance selection_best_distance
selection_best_pvalue selection_contig_supported_fraction orientation_alignment_fraction
consensus_confidence_min_fraction mixed_mean_af ompa_identity_percent ompa_callable_fraction
ompa_locus_read_supported_fraction plasmid_breadth_1x plasmid_consensus_non_N_fraction
mean_depth breadth_1x breadth_min_depth consensus_non_N_fraction allele_frequency'''.split())


def format_summary_row(row):
    """Display decimal measurements to two places without changing evidence."""
    result = dict(row)
    for field in DECIMAL_FIELDS & row.keys():
        value = row[field]
        if value == '' or value is None:
            continue
        number = float(value)
        if math.isfinite(number):
            result[field] = f'{number:.2f}'
    return result

# The PDF's measurements, in report order. Composite PDF cells have separate
# columns here so counts, fractions and identifiers remain usable in a TSV.
PDF_SUMMARY_FIELDS = '''sample assembly_method pipeline_version
qc_status ref_reference total_length num_contigs called_bases called_genome_percent n_bases n_percent gc_percent called_block_n50
raw_reads trimmed_reads raw_q30_percent trimmed_q30_percent host_removal_status taxon_extraction_status host_removed_reads host_filtered_reads assembly_input_reads taxon_extraction_taxid aligned_reads_before_dedup ref_mapped_reads ref_mean_depth ref_coverage_percent ref_callable_percent
variant_reference variant_caller variant_status variant_callable_percent filtered_variants snps insertions deletions
orientation_status orientation_reference orientation_input_strand orientation_rotation
denovo_status denovo_reason assembly_reference selection_status selection_query_source selection_best_candidate selection_best_distance selection_rejection_reasons selection_assembly_support selection_mash_distance denovo_assembler denovo_contigs denovo_length hybrid_contig_bases hybrid_reference_gap_bases hybrid_conflict_bases assembly_read_correction assembly_read_merging assembly_merged_pairs assembly_unmerged_pairs
gap_fill_status gap_filled_bases gap_filled_repeat_bases gap_filled_reference_repeat_bases gap_filled_tandem_repeat_bases gap_fill_remaining_masked_bases
consensus_confidence_status consensus_confidence_added_mask_bases consensus_confidence_min_gq consensus_confidence_min_fraction consensus_confidence_masked_low_gq consensus_confidence_masked_allele_conflict consensus_confidence_repeat_rescued_bases_preserved circular_recovered_bases deletion_resolved_mask_bases
genotype_status genotype genotype_identity genotype_locus_coverage mlst_st mlst_status mlst_chlamydiales_st mlst_chlamydiales_status mlst_database_version ct_typing_status ct_reference_candidate ct_ani ct_ani_aligned_fraction ct_mash_distance
ompa_typing_status ompa_genovar ompa_candidate_genovar ompa_reference_variant ompa_identity_percent ompa_callable_fraction ompa_diagnostic_sites_supported ompa_diagnostic_sites ompa_informative_diagnostic_sites ompa_excluded_catalogue_sites ompa_locus_read_supported_fraction ompa_read_support_status ompa_mixed_sites ompa_database_version
annotation_status annotation_cds annotation_trna annotation_rrna mixed_status mixed_sites mixed_mean_af
plasmid_status plasmid_reference_candidate plasmid_identification_status plasmid_compatible_candidates plasmid_tied_candidates plasmid_mapped_fragments plasmid_junction_reads plasmid_breadth_1x plasmid_consensus_non_N_fraction
plasmid_mlst_status plasmid_mlst_st plasmid_mlst_loci_exact plasmid_mlst_loci_complete plasmid_mlst_profile plasmid_mlst_database_version'''.split()


def pdf_summary_row(row, plasmid, settings):
    """Use the same evidence as the PDF; unavailable values remain blank."""
    result = {field: row.get(field, '') for field in PDF_SUMMARY_FIELDS}
    result['pipeline_version'] = settings.get('pipeline_version', '')
    for field in ['reference_candidate', 'tied_candidates', 'breadth_1x', 'consensus_non_N_fraction']:
        result['plasmid_' + field] = (plasmid or {}).get(field, '')
    return result


def write_pdf_summary(path, data):
    """Write one PDF-field row per sample from (summary, plasmid, settings)."""
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=PDF_SUMMARY_FIELDS, delimiter='\t')
        writer.writeheader()
        writer.writerows(format_summary_row(pdf_summary_row(*record)) for record in data)


def fasta(path):
    records = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f'Duplicate FASTA identifier: {name}')
            records[name] = ''
        elif line.strip():
            if not records:
                raise ValueError('FASTA sequence before header')
            records[name] += line.strip().upper()
    if not records or any(not sequence for sequence in records.values()):
        raise ValueError('Empty consensus FASTA')
    return records


def rows(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def n50(lengths):
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= sum(lengths) / 2:
            return length
    return 0


def read_stats(path):
    data = rows(path)
    counts = sum(int(row['num_seqs'].replace(',', '')) for row in data)
    bases = sum(int(row['sum_len'].replace(',', '')) for row in data)
    q30 = sum(float(row.get('Q30(%)', 0)) * int(row['sum_len'].replace(',', '')) for row in data) / bases if bases else ''
    return counts, q30


def sample_annotation_records(sample, chromosomes, plasmids):
    """Assign sample-based IDs without changing sequence content or order."""
    named, name_map = {}, {}
    for role, records in [('chromosome', chromosomes), ('plasmid', plasmids)]:
        for index, (original, sequence) in enumerate(records.items(), 1):
            if role == 'chromosome' and len(records) == 1:
                identifier = sample
            elif role == 'plasmid' and len(records) == 1:
                identifier = sample + '_plasmid'
            else:
                identifier = f'{sample}_{role}_{index}'
            named[identifier] = sequence
            name_map[identifier] = original
    return named, name_map


def prepare(args):
    settings = json.loads(Path(args.settings).read_text())
    records = fasta(args.consensus)
    sequences = list(records.values())
    length = sum(map(len, sequences))
    called = sum(sum(seq.count(base) for base in 'ACGT') for seq in sequences)
    n_bases = sum(seq.count('N') for seq in sequences)
    expected = sum(int(line.split('\t')[1]) for line in Path(args.fai).read_text().splitlines())
    raw, raw_q30 = read_stats(args.raw_stats)
    trimmed, trim_q30 = read_stats(args.trim_stats)
    coverage = rows(args.coverage)
    if {row['sample'] for row in coverage} != {args.sample}:
        raise ValueError('Coverage report sample does not match task sample')
    if {row['contig'] for row in coverage} != set(records):
        raise ValueError('Coverage and consensus reference identifiers differ')
    weight = sum(int(row['length']) for row in coverage)
    mean = sum(float(row['mean_depth']) * int(row['length']) for row in coverage) / weight
    breadth = sum(float(row['percent_covered']) * int(row['length']) for row in coverage) / weight
    callable_percent = sum(float(row['percent_callable']) * int(row['length']) for row in coverage) / weight
    fraction = called / expected
    row = {field: '' for field in FIELDS}
    method = settings.get('assembly_method', 'reference')
    row.update(sample=args.sample, assembly_method='hybrid-reference' if method == 'hybrid' else 'reference-guided', total_length=length,
        num_contigs=len(records), n50=n50([len(seq) for seq in sequences]), called_bases=called,
        called_genome_percent=100 * fraction, n_bases=n_bases, n_percent=100 * n_bases / length,
        gc_percent=100 * sum(seq.count('G') + seq.count('C') for seq in sequences) / called if called else '',
        called_block_n50=n50([len(block) for seq in sequences for block in re.findall('[ACGT]+', seq)]),
        raw_reads=raw, trimmed_reads=trimmed, raw_q30_percent=raw_q30, trimmed_q30_percent=trim_q30,
        analysis_reads=int(Path(args.final_count).read_text()), ref_mapped_reads=int(Path(args.final_count).read_text()),
        aligned_reads_before_dedup=int(Path(args.aligned_count).read_text()), ref_reference=';'.join(records),
        ref_mean_depth=mean, ref_coverage_percent=breadth, ref_callable_percent=callable_percent,
        denovo_status='DISABLED', denovo_reason='REFERENCE_GUIDED_ONLY', ref_guided_status='COMPLETE',
        phylogeny_status='NOT_RUN')
    row.update(variant_caller=settings.get('variant_caller', 'gatk'),
               variant_reference=Path(settings.get('variant_reference', '')).stem)
    if method == 'hybrid':
        row['denovo_assembler']=settings.get('denovo_assembler','spades')
        row.update(denovo_status='NOT_COMPLETED', denovo_reason='ASSEMBLY_METADATA_PENDING')
    row['consensus_confidence_status'] = 'NOT_COMPLETED' if settings.get('consensus_confidence_enabled',False) else 'DISABLED'
    row['gap_fill_status'] = 'NOT_COMPLETED' if settings.get('gap_filling_enabled', False) else 'DISABLED'
    row['assembly_read_correction'] = 'NOT_COMPLETED' if settings.get('assembly_read_correction', False) else 'DISABLED'
    row['assembly_read_merging'] = 'NOT_COMPLETED' if settings.get('assembly_read_merging', False) else 'DISABLED'
    row['orientation_status'] = 'NOT_COMPLETED' if settings.get('orient_consensus', False) else 'DISABLED'
    row['mlst_status'] = ('NOT_COMPLETED' if called else 'SKIPPED_NO_CALLED_SEQUENCE') if settings.get('mlst_enabled',False) else 'DISABLED'
    row['mlst_chlamydiales_status'] = row['mlst_status']
    row['ompa_typing_status'] = 'NOT_COMPLETED' if settings.get('ompa_typing_enabled', False) else 'DISABLED'
    row['host_removal_status'] = 'NOT_COMPLETED' if settings.get('host_removal_enabled', False) else 'DISABLED'
    row['taxon_extraction_status'] = 'NOT_COMPLETED' if settings.get('taxon_extraction_enabled', False) else 'DISABLED'
    row['plasmid_mlst_status'] = 'NOT_COMPLETED' if settings.get('plasmid_mlst_enabled', False) else 'DISABLED'
    row['qc_status'] = 'PASS' if fraction >= settings['min_final_called_fraction'] else 'LOW_CALLED_FRACTION' if called else 'NO_CALLED_SEQUENCE'
    row['qc_reason'] = 'PASS' if row['qc_status'] == 'PASS' else row['qc_status']
    variant_counts = dict(filtered_variants=0, snps=0, insertions=0, deletions=0)
    with gzip.open(args.variants, 'rt') as handle:
        vcf_contigs = []
        for line in handle:
            if line.startswith('##contig=<ID='):
                vcf_contigs.append(line.split('ID=', 1)[1].split(',', 1)[0].split('>', 1)[0])
            if line.startswith('#'):
                continue
            parts = line.split('\t')
            ref, alt = parts[3], parts[4]
            variant_counts['filtered_variants'] += 1
            if len(ref) == len(alt) == 1:
                variant_counts['snps'] += 1
            elif len(alt) > len(ref):
                variant_counts['insertions'] += 1
            elif len(ref) > len(alt):
                variant_counts['deletions'] += 1
    row.update(variant_counts)
    if vcf_contigs:
        row['variant_reference'] = ';'.join(vcf_contigs)
    plasmid = None
    if args.plasmid_report:
        plasmid_rows = rows(args.plasmid_report)
        if len(plasmid_rows) != 1 or plasmid_rows[0]['sample'] != args.sample:
            raise ValueError('Plasmid report sample does not match task sample')
        plasmid = plasmid_rows[0]
        row.update(plasmid_status=plasmid['detection'], plasmid_length=sum(map(len, fasta(args.plasmid_consensus).values())))
        for target, source in [('plasmid_identification_status','identification_status'),
                ('plasmid_compatible_candidates','compatible_candidates'), ('plasmid_diagnostic_positions_callable','diagnostic_positions_callable'),
                ('plasmid_mapped_fragments','mapped_fragments'), ('plasmid_junction_reads','circular_junction_reads'),
                ('plasmid_junction_fragments','circular_junction_fragments'), ('plasmid_circular_mapping','circular_mapping')]:
            row[target] = plasmid.get(source, '')
    else:
        row['plasmid_status'] = 'DISABLED'
    annotation_chromosomes = {name: seq for name, seq in records.items() if any(base in seq for base in 'ACGT')}
    annotation_plasmids = {}
    if plasmid and plasmid['detection'] == 'detected' and float(plasmid['consensus_non_N_fraction']) * 100 >= settings['annotation_min_coverage']:
        for name, seq in fasta(args.plasmid_consensus).items():
            if name in annotation_chromosomes:
                raise ValueError('Plasmid and chromosome consensus identifiers collide')
            annotation_plasmids[name] = seq
    annotation_records, annotation_name_map = sample_annotation_records(args.sample, annotation_chromosomes, annotation_plasmids)
    row['annotation_status'] = 'DISABLED' if not settings['annotation_enabled'] else 'SKIPPED_LOW_CALLED_FRACTION'
    if settings['annotation_enabled'] and fraction * 100 >= settings['annotation_min_coverage']:
        Path('annotation.fasta').write_text(''.join(f'>{name}\n{seq}\n' for name, seq in annotation_records.items()))
        row['annotation_status'] = 'NOT_COMPLETED'
    row['ct_typing_status'] = 'DISABLED' if not settings['ct_typing_enabled'] else 'SKIPPED_LOW_CALLED_FRACTION'
    if settings['ct_typing_enabled'] and fraction >= settings['ct_typing_min_called_fraction']:
        Path('genome_typing.fasta').write_text(Path(args.consensus).read_text())
        row['ct_typing_status'] = 'NOT_COMPLETED'
    row['genotype_status'] = 'DISABLED' if not settings.get('ompa_typing_enabled',False) else 'SKIPPED_NO_CALLED_SEQUENCE' if not called else 'NOT_COMPLETED'
    row['mixed_status'] = 'DISABLED' if not settings['mixed_detection_enabled'] else 'NOT_COMPLETED'
    Path(f'{args.sample}.metrics.json').write_text(json.dumps(dict(summary=row, plasmid=plasmid,
        annotation_contigs=list(annotation_records), annotation_name_map=annotation_name_map), indent=2) + '\n')
    print('true' if called else 'false')


def variant_metrics(args):
    coverage = rows(args.coverage)
    if not coverage or {row['sample'] for row in coverage} != {args.sample}:
        raise ValueError('Common-reference coverage sample differs from task sample')
    length = sum(int(row['length']) for row in coverage)
    called = sum(float(row['percent_callable']) * int(row['length']) for row in coverage) / length
    metadata = dict(sample=args.sample, variant_mapped_reads=int(Path(args.mapped_count).read_text()),
        variant_mean_depth=sum(float(row['mean_depth']) * int(row['length']) for row in coverage) / length,
        variant_callable_percent=called,
        variant_coverage_percent=sum(float(row['percent_covered']) * int(row['length']) for row in coverage) / length,
        variant_status='PASS' if called / 100 >= args.min_callable else 'LOW_COMMON_REFERENCE_CALLABILITY' if called else 'NO_CALLABLE_SEQUENCE')
    Path(f'{args.sample}.variant_metrics.json').write_text(json.dumps(metadata, indent=2) + '\n')



def mixed(row, path, settings):
    sites = []
    for line in Path(path).read_text().splitlines():
        contig, pos, ref, alts, depth, ad, adf, adr = line.split('\t')
        if depth == '.' or int(depth) < settings['mixed_min_depth']:
            continue
        if any('.' in values.split(',') for values in (ad, adf, adr)):
            continue
        counts, forward, reverse = [[int(x) for x in values.split(',')] for values in (ad, adf, adr)]
        for index, alt in enumerate(alts.split(','), 1):
            if any(index >= len(values) for values in (counts, forward, reverse)):
                continue
            if not (len(ref) == len(alt) == 1 and ref in 'ACGT' and alt in 'ACGT'):
                continue
            fraction = counts[index] / int(depth)
            if settings['mixed_min_af'] <= fraction <= settings['mixed_max_af'] and min(forward[index], reverse[index]) >= settings['mixed_min_strand_reads']:
                sites.append(dict(contig=contig, position=int(pos), ref=ref, alt=alt, depth=int(depth), allele_frequency=fraction,
                                  forward_alt=forward[index], reverse_alt=reverse[index]))
    row.update(mixed_sites=len(sites), mixed_mean_af=sum(site['allele_frequency'] for site in sites) / len(sites) if sites else '')
    row['mixed_status'] = 'MIXED_STRAIN_WARNING' if len(sites) > settings['mixed_het_threshold'] else 'INTERMEDIATE_ALLELES' if sites else 'NO_INTERMEDIATE_ALLELES'
    return sites


def annotation(row, path, expected_contigs):
    data = json.loads(Path(path).read_text())
    if not isinstance(data.get('features'), list) or not isinstance(data.get('sequences'), list):
        raise ValueError('Bakta JSON is missing features or sequences')
    if {sequence['id'] for sequence in data['sequences']} != set(expected_contigs):
        raise ValueError('Bakta sequence identifiers differ from submitted consensus identifiers')
    features = data['features']
    row.update(annotation_status='COMPLETE',
        annotation_cds=sum(f.get('type') == 'cds' for f in features),
        annotation_trna=sum(f.get('type') == 'tRNA' for f in features),
        annotation_rrna=sum(f.get('type') == 'rRNA' for f in features),
        annotation_hypothetical=sum(bool(f.get('hypothetical', False)) or f.get('product') == 'hypothetical protein' for f in features if f.get('type') == 'cds'),
        annotation_pseudogene=sum(bool(f.get('pseudo')) for f in features))


def genome_typing(row, ani_path, mash_path):
    anis = []
    for line in Path(ani_path).read_text().splitlines():
        query, reference, value, aligned, total = line.split('\t')
        anis.append(dict(reference=Path(reference).stem, ani=float(value), fraction=int(aligned) / int(total)))
    mash = [line.split('\t') for line in Path(mash_path).read_text().splitlines()]
    mash = sorted(mash, key=lambda f: (float(f[2]), f[0]))
    if mash:
        row['ct_mash_distance'] = float(mash[0][2])
    if not anis:
        row['ct_typing_status'] = 'NO_ANI_MATCH'
        return
    best = sorted(anis, key=lambda hit: (-hit['ani'], -hit['fraction'], hit['reference']))[0]
    row.update(ct_reference_candidate=best['reference'], ct_ani=best['ani'], ct_ani_aligned_fraction=best['fraction'])
    if best['fraction'] < 0.95:
        row['ct_typing_status'] = 'LOW_ANI_ALIGNMENT_FRACTION'
    elif any(hit['reference'] != best['reference'] and hit['fraction'] >= 0.95 and abs(hit['ani'] - best['ani']) < 0.001 for hit in anis):
        row['ct_typing_status'] = 'AMBIGUOUS_REFERENCE_MATCH'
    elif mash and Path(mash[0][0]).stem != best['reference']:
        row['ct_typing_status'] = 'DISCORDANT_REFERENCE_MATCHES'
    else:
        row['ct_typing_status'] = 'REFERENCE_MATCH'


def pdf_report(row, plasmid, settings, path):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak
    styles = getSampleStyleSheet()
    styles.add(ParagraphStyle(name='Value', fontName='Helvetica', fontSize=9, leading=12))
    styles.add(ParagraphStyle(name='Interpretation', fontName='Helvetica', fontSize=8, leading=10))
    styles.add(ParagraphStyle(name='Section', fontName='Helvetica-Bold', fontSize=12, leading=15, textColor=colors.HexColor('#164E63'), spaceBefore=12, spaceAfter=7))
    content = []
    def title(text):
        content.append(Paragraph(escape(text), styles['Section']))
    def display(value):
        if value == '' or value is None:
            return 'Not available / not run'
        if isinstance(value, float):
            return f'{value:,.3f}'
        return str(value)
    def table(items):
        cells = [[Paragraph(escape(str(label)), styles['Value']), Paragraph(escape(display(value)), styles['Value'])] for label, value in items]
        t = Table(cells, colWidths=[205, 323], hAlign='LEFT')
        t.setStyle(TableStyle([('VALIGN', (0, 0), (-1, -1), 'TOP'), ('ROWBACKGROUNDS', (0, 0), (-1, -1), [colors.HexColor('#F1F5F9'), colors.white]),
            ('LEFTPADDING', (0, 0), (-1, -1), 8), ('RIGHTPADDING', (0, 0), (-1, -1), 8), ('TOPPADDING', (0, 0), (-1, -1), 4), ('BOTTOMPADDING', (0, 0), (-1, -1), 4)]))
        content.append(t)
    content.append(Paragraph('Chlamydia trachomatis consensus report', styles['Title']))
    content.append(Paragraph('Sample: ' + escape(row['sample']), styles['Heading2']))
    content.append(Paragraph(escape(row['assembly_method']) + ' assembly | ct-assembler ' + escape(settings['pipeline_version']), styles['Value']))
    title('Consensus quality')
    table([('QC status', row['qc_status']), ('Reference', row['ref_reference']), ('Consensus length (bp)', row['total_length']),
        ('Reference sequences', row['num_contigs']), ('Called A/C/G/T bases', row['called_bases']), ('Called bases / reference length (%)', row['called_genome_percent']),
        ('Masked N bases / N (%)', f'{display(row.get("n_bases", ""))} / {display(row["n_percent"])}'), ('GC among called bases (%)', row['gc_percent']), ('Called-block N50 (bp)', row['called_block_n50'])])
    title('Read quality and reference coverage')
    table([('Raw reads (mates counted individually)', row['raw_reads']), ('Trimmed reads', row['trimmed_reads']), ('Raw Q30 bases (%)', row['raw_q30_percent']),
        ('Trimmed Q30 bases (%)', row['trimmed_q30_percent']),
        ('Host removal / taxon extraction', f'{row.get("host_removal_status", "")} / {row.get("taxon_extraction_status", "")}'),
        ('Host removed / retained reads before trimming', f'{row.get("host_removed_reads", "")} / {row.get("host_filtered_reads", "")}'),
        ('Assembly input reads / extracted taxon', f'{row.get("assembly_input_reads", "")} / {row.get("taxon_extraction_taxid", "")}'), ('Mapped reads before duplicate removal', row['aligned_reads_before_dedup']),
        ('Final mapped reads after subsampling', row['ref_mapped_reads']), ('Quality-filtered mean depth', row['ref_mean_depth']),
        ('Reference breadth at >=1x (%)', row['ref_coverage_percent']), ('Reference breadth at minimum depth (%)', row['ref_callable_percent'])])
    content.append(PageBreak())
    title('Common-reference variants')
    table([('Variant reference / caller', f'{row.get("variant_reference", "")} / {row.get("variant_caller", "")}'),
        ('Common-reference callability', row.get('variant_status', '')),
        ('Callable common-reference positions (%)', row.get('variant_callable_percent', '')),
        ('Total filtered records', row['filtered_variants']), ('SNPs / insertions / deletions', f'{row["snps"]} / {row["insertions"]} / {row["deletions"]}')])
    title('Chromosome orientation')
    table([('Orientation status / reference', f'{row.get("orientation_status", "")} / {row.get("orientation_reference", "")}'),
        ('Input strand / rotation offset (0-based)', f'{row.get("orientation_input_strand", "")} / {row.get("orientation_rotation", "")}')])
    if row['assembly_method'] == 'hybrid-reference':
        title('Hybrid-reference construction')
        table([('De novo status / reason', f'{row.get("denovo_status", "")} / {row.get("denovo_reason", "")}')])
        table([('Selected RefSeq chromosome', row.get('assembly_reference', '')), ('Selection evidence', row.get('selection_status', '')), ('Selection read source', row.get('selection_query_source', '')),
            ('Best read candidate / distance', f'{row.get("selection_best_candidate", "")} / {row.get("selection_best_distance", "")}'),
            ('Fallback reason', row.get('selection_rejection_reasons', '')),
            ('Contig support for template', row.get('selection_assembly_support', '')),
            ('Mash distance', row.get('selection_mash_distance', '')), ('De novo assembler', row.get('denovo_assembler','')), ('De novo contigs / total bases', f'{row.get("denovo_contigs", "")} / {row.get("denovo_length", "")}'),
            ('Contig-supported / reference-filled bases', f'{row.get("hybrid_contig_bases", "")} / {row.get("hybrid_reference_gap_bases", "")}'),
            ('Conflicting bases retained from reference', row.get('hybrid_conflict_bases', ''))])
        if row.get('assembly_read_correction', 'DISABLED') != 'DISABLED' or row.get('assembly_read_merging', 'DISABLED') != 'DISABLED':
            table([('Assembly correction / pair merging', f'{row.get("assembly_read_correction", "")} / {row.get("assembly_read_merging", "")}'),
                ('Merged / unmerged input pairs', f'{row.get("assembly_merged_pairs", "")} / {row.get("assembly_unmerged_pairs", "")}')])
        title('Read-supported gap filling')
        table([('Gap-filling status', row.get('gap_fill_status', '')),
            ('Recovered bases / shared-repeat bases', f'{row.get("gap_filled_bases", "")} / {row.get("gap_filled_repeat_bases", "")}'),
            ('Reference / tandem-repeat bases', f'{row.get("gap_filled_reference_repeat_bases", "")} / {row.get("gap_filled_tandem_repeat_bases", "")}'),
            ('Remaining masked reference positions', row.get('gap_fill_remaining_masked_bases', ''))])
    title('Consensus confidence')
    table([('Confidence check status', row.get('consensus_confidence_status','')),
        ('Additional masked reference positions', row.get('consensus_confidence_added_mask_bases','')),
        ('Minimum genotype quality / reference fraction', f'{row.get("consensus_confidence_min_gq","")} / {row.get("consensus_confidence_min_fraction","")}'),
        ('Low genotype quality / conflicting alleles', f'{row.get("consensus_confidence_masked_low_gq","")} / {row.get("consensus_confidence_masked_allele_conflict","")}'),
        ('Repeats / circular bases / deletion Ns', f'{row.get("consensus_confidence_repeat_rescued_bases_preserved","")} / {row.get("circular_recovered_bases","")} / {row.get("deletion_resolved_mask_bases","")}')])
    content.append(PageBreak())
    title('Typing')
    table([('ompA evidence status', row['genotype_status']), ('ompA genotype', row['genotype']), ('ompA identity (%)', row['genotype_identity']),
        ('ompA callable fraction (%)', row['genotype_locus_coverage']), ('C. trachomatis MLST', row['mlst_st']), ('C. trachomatis MLST status', row.get('mlst_status','')), ('Chlamydiales MLST', row['mlst_chlamydiales_st']), ('Chlamydiales MLST status', row.get('mlst_chlamydiales_status','')), ('MLST database snapshot', row.get('mlst_database_version','')),
        ('Genome reference matching', row['ct_typing_status']), ('Closest reference candidate', row['ct_reference_candidate']), ('ANI (%)', row['ct_ani']),
        ('ANI aligned-query fraction', row['ct_ani_aligned_fraction']), ('Mash distance', row['ct_mash_distance'])])
    title('Experimental full-locus ompA typing')
    table([('Typing status', row.get('ompa_typing_status', 'DISABLED')),
        ('Assigned / candidate genovar', f'{row.get("ompa_genovar", "")} / {row.get("ompa_candidate_genovar", "")}'),
        ('Exact reference variant', row.get('ompa_reference_variant', '')),
        ('Full-locus identity (%) / callable fraction', f'{display(row.get("ompa_identity_percent", ""))} / {display(row.get("ompa_callable_fraction", ""))}'),
        ('Read-supported / assessed diagnostic sites', f'{row.get("ompa_diagnostic_sites_supported", "")} / {row.get("ompa_diagnostic_sites", "")}'),
        ('Informative / excluded catalogue sites', f'{row.get("ompa_informative_diagnostic_sites", "")} / {row.get("ompa_excluded_catalogue_sites", "")}'),
        ('Locus read-supported fraction', row.get('ompa_locus_read_supported_fraction', '')),
        ('Diagnostic read support / mixed sites', f'{row.get("ompa_read_support_status", "")} / {row.get("ompa_mixed_sites", "")}'),
        ('Curated database version', row.get('ompa_database_version', ''))])
    title('Bakta annotation and mixed-allele evidence')
    table([('Annotation status', row['annotation_status']), ('CDSs / tRNAs / rRNAs', f'{display(row["annotation_cds"])} / {display(row["annotation_trna"])} / {display(row["annotation_rrna"])}'),
        ('Mixed-allele status', row['mixed_status']), ('Intermediate-frequency SNP alleles', row['mixed_sites']), ('Mean intermediate allele fraction', row['mixed_mean_af'])])
    content.append(PageBreak())
    title('Plasmid evidence')
    def candidate_list(value):
        candidates = value.split(';') if value else []
        return '; '.join(candidates[:3]) + (f' (plus {len(candidates) - 3} alternatives)' if len(candidates) > 3 else '')
    table([('Detection', row['plasmid_status']), ('Reference candidate', plasmid.get('reference_candidate', '') if plasmid else ''),
        ('Reference identification', row.get('plasmid_identification_status', '')),
        ('Compatible candidates at assessed SNP sites', candidate_list(row.get('plasmid_compatible_candidates', ''))),
        ('Tied screen candidates', candidate_list(plasmid.get('tied_candidates', '') if plasmid else '')),
        ('Mapped fragments / junction-spanning reads', f'{row.get("plasmid_mapped_fragments", "")} / {row.get("plasmid_junction_reads", "")}'),
        ('Quality-filtered breadth (fraction)', plasmid.get('breadth_1x', '') if plasmid else ''),
        ('Consensus non-N fraction', plasmid.get('consensus_non_N_fraction', '') if plasmid else '')])
    title('Plasmid MLST - PubMLST scheme 40')
    table([('Plasmid typing status', row.get('plasmid_mlst_status', 'DISABLED')),
        ('Plasmid sequence type (ST)', row.get('plasmid_mlst_st', '')),
        ('Exact / complete loci (of 8)', f'{row.get("plasmid_mlst_loci_exact", "")} / {row.get("plasmid_mlst_loci_complete", "")}'),
        ('Allele profile (CHLAM0895-CHLAM0902)', row.get('plasmid_mlst_profile', '').replace(';', '; ')),
        ('Database version', row.get('plasmid_mlst_database_version', ''))])
    content.append(Spacer(1, 6))
    content.append(Paragraph('Interpretation: called fraction measures usable sequence. Recovery requires read evidence; repeat-copy differences remain unresolved. Circular boundaries receive separate validation, and accepted deletion cores can have zero depth. Variants use independent common-reference read mapping. Plasmid coverage selects between two mapping views without summing duplicate evidence. Panel compatibility concerns assessed SNP sites and does not establish exact identity, strain or circular completeness. Plasmid ST requires eight exact, unambiguous registered alleles and a unique full profile; masked or partial loci receive no ST. Novel candidates are relative to the database snapshot and need curation. Plasmid ST is separate from chromosome MLST or ompA genovar. Intermediate alleles are screening evidence. Missing values indicate analyses not run. Phylogeny is not performed.', styles['Interpretation']))
    def footer(canvas, doc):
        canvas.setFont('Helvetica', 8)
        canvas.setFillColor(colors.HexColor('#475569'))
        canvas.drawString(42, 25, row['sample'] + ' | Reference-guided consensus')
        canvas.drawRightString(570, 25, f'Page {doc.page}')
    SimpleDocTemplate(str(path), pagesize=letter, leftMargin=42, rightMargin=42, topMargin=36, bottomMargin=42).build(content, onFirstPage=footer, onLaterPages=footer)


def batch(args):
    manifest = json.loads(Path(args.manifest).read_text())
    samples, settings = manifest['samples'], manifest['settings']
    if len(samples) != len(set(samples)):
        raise ValueError('Duplicate input sample IDs')
    records, paths = manifest['records'], manifest['paths']
    if len(records) != len(paths):
        raise ValueError('Manifest metadata and paths differ in length')
    by_sample = {sample: {} for sample in samples}
    for record, path in zip(records, paths):
        sample, kind = record['sample'], record['kind']
        if sample not in by_sample:
            raise ValueError(f'Unknown sample in report manifest: {sample}')
        if kind in by_sample[sample]:
            raise ValueError(f'Duplicate {kind} output for sample {sample}')
        by_sample[sample][kind] = path
    output, plasmid_rows, mixed_rows, pdf_rows = [], [], [], []
    for sample in sorted(samples):
        data = by_sample[sample]
        base = json.loads(Path(data['metrics']).read_text()) if 'metrics' in data else dict(summary={field: '' for field in FIELDS}, plasmid=None)
        row = base['summary']
        if row['sample'] and row['sample'] != sample:
            raise ValueError('Metrics sample differs from manifest sample')
        row['sample'] = sample
        if not row.get('mlst_status'):
            row['mlst_status']='NOT_COMPLETED' if settings.get('mlst_enabled',False) else 'DISABLED'
            row['mlst_chlamydiales_status']=row['mlst_status']
        if not row.get('plasmid_mlst_status'):
            row['plasmid_mlst_status'] = 'NOT_COMPLETED' if settings.get('plasmid_mlst_enabled', False) else 'DISABLED'
        if 'metrics' not in data:
            row.update(qc_status='NOT_COMPLETED', qc_reason='REQUIRED_METRICS_UNAVAILABLE')
        if 'read_filter' in data:
            filtered = json.loads(Path(data['read_filter']).read_text())
            if filtered['sample'] != sample:
                raise ValueError('Read filtering sample differs from manifest')
            row.update({field: filtered['summary'][field] for field in READ_FILTER_FIELDS})
        if 'assembly' in data:
            assembly = json.loads(Path(data['assembly']).read_text())
            if assembly['sample'] != sample:
                raise ValueError('Assembly metadata sample differs from manifest')
            base['assembly'] = assembly
            row.update({field: assembly[field] for field in FIELDS if field in assembly})
            row.update(assembly_method='hybrid-reference', ref_reference=assembly['assembly_reference'],
                       denovo_reason=assembly.get('denovo_reason', 'NO_TARGET_READS' if assembly['denovo_status'] == 'NO_TARGET_READS' else ''))
        if 'variant_metrics' in data:
            metrics = json.loads(Path(data['variant_metrics']).read_text())
            if metrics['sample'] != sample:
                raise ValueError('Variant metrics sample differs from manifest')
            row.update({field: metrics[field] for field in FIELDS if field in metrics})
        if 'gapfill' in data:
            gaps = json.loads(Path(data['gapfill']).read_text())
            if gaps['sample'] != sample:
                raise ValueError('Gap-filling sample differs from manifest')
            row.update({field: gaps[field] for field in FIELDS if field in gaps})
        if 'consensus_confidence' in data:
            confidence = json.loads(Path(data['consensus_confidence']).read_text())
            if confidence['sample'] != sample:
                raise ValueError('Consensus confidence sample differs from manifest')
            row.update({field:confidence[field] for field in FIELDS if field in confidence})
        if 'assembly_preprocessing' in data:
            preprocessing = json.loads(Path(data['assembly_preprocessing']).read_text())
            if preprocessing['sample'] != sample:
                raise ValueError('Assembly preprocessing sample differs from manifest')
            row.update({field: preprocessing[field] for field in FIELDS if field in preprocessing})
        if 'orientation' in data:
            oriented = json.loads(Path(data['orientation']).read_text())
            if oriented['sample'] != sample:
                raise ValueError('Orientation sample differs from manifest')
            row.update({field: oriented[field] for field in FIELDS if field in oriented})
        if 'chromosome_mlst' in data:
            mlst=json.loads(Path(data['chromosome_mlst']).read_text())
            if mlst['sample']!=sample or mlst['summary']['sample']!=sample:raise ValueError('Chromosome MLST sample differs from manifest')
            row.update({field:mlst['summary'][field] for field in ['mlst_st','mlst_chlamydiales_st']+MLST_FIELDS})
        if 'ompa_robust' in data:
            ompa=json.loads(Path(data['ompa_robust']).read_text())
            if ompa['sample']!=sample or ompa['summary']['sample']!=sample:
                raise ValueError('Robust ompA sample differs from manifest')
            row.update({field:ompa['summary'][field] for field in OMPA_FIELDS})
            # Existing genotype columns now expose the independently verified ompA call.
            row.update(genotype=row['ompa_genovar'],genotype_status=row['ompa_typing_status'],
                genotype_identity=row['ompa_identity_percent'],
                genotype_locus_coverage=100*float(row['ompa_callable_fraction']) if row['ompa_callable_fraction']!='' else '')
        if 'annotation' in data:
            annotation(row, data['annotation'], base['annotation_contigs'])
            if 'annotation_bam' not in data:
                row['annotation_status'] = 'ANNOTATED_MAPPING_NOT_COMPLETED'
        if 'mixed' in data:
            for site in mixed(row, data['mixed'], settings):
                mixed_rows.append(dict(sample=sample, **site))
        if 'ani' in data and 'mash' in data:
            genome_typing(row, data['ani'], data['mash'])
        if 'plasmid_mlst' in data:
            plasmid_mlst = json.loads(Path(data['plasmid_mlst']).read_text())
            if plasmid_mlst['sample'] != sample or plasmid_mlst['summary']['sample'] != sample:
                raise ValueError('Plasmid MLST sample differs from manifest')
            base['plasmid_mlst'] = plasmid_mlst
            row.update({field: plasmid_mlst['summary'][field] for field in PLASMID_MLST_FIELDS})
        if base['plasmid']:
            plasmid_rows.append(dict(base['plasmid'], **{field: row.get(field, '') for field in PLASMID_MLST_FIELDS}))
        output.append(row)
        pdf_rows.append((row, base['plasmid'], settings))
        Path(f'{sample}.summary.json').write_text(json.dumps(row, indent=2) + '\n')
        pdf_report(row, base['plasmid'], settings, Path(f'{sample}_ct_assembler_report.pdf'))
    def write_table(path, fields, data, delimiter='\t'):
        with Path(path).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter, extrasaction='ignore')
            writer.writeheader()
            writer.writerows(format_summary_row(row) for row in data)
    write_table('ct_assembler_all_samples_summary.csv', FIELDS, output, ',')
    write_table('ct_assembler_all_samples_summary.tsv', FIELDS, output)
    write_pdf_summary('ct_assembler_summary.tsv', pdf_rows)
    write_table('read_filtering_summary.tsv', ['sample'] + READ_FILTER_FIELDS, output)
    write_table('annotation_summary.tsv', ['sample', 'annotation_status', 'annotation_cds', 'annotation_trna', 'annotation_rrna', 'annotation_hypothetical', 'annotation_pseudogene'], output)
    write_table('mixed_detection_summary.tsv', ['sample', 'mixed_status', 'mixed_sites', 'mixed_mean_af'], output)
    write_table('mixed_allele_sites.tsv', ['sample', 'contig', 'position', 'ref', 'alt', 'depth', 'allele_frequency', 'forward_alt', 'reverse_alt'], mixed_rows)
    write_table('plasmid_summary.tsv', ['sample', 'detection', 'reference_candidate', 'tied_candidates', 'reference_length', 'mapped_reads', 'mapped_fragments', 'mean_depth', 'breadth_1x', 'breadth_min_depth', 'consensus_non_N_fraction', 'identification_status', 'compatible_candidates', 'diagnostic_positions_callable', 'circular_junction_reads', 'circular_junction_fragments', 'circular_mapping'] + PLASMID_MLST_FIELDS, plasmid_rows)
    write_table('plasmid_mlst_summary.tsv', ['sample'] + PLASMID_MLST_FIELDS, output)
    write_table('ompa_typing_summary.tsv', ['sample','genotype','genotype_status'] + OMPA_FIELDS, output)
    write_table('mlst_summary.tsv', ['sample','mlst_st','mlst_chlamydiales_st']+MLST_FIELDS, output)
    write_table('typing_summary.tsv', ['sample', 'genotype_status', 'genotype', 'genotype_identity', 'genotype_locus_coverage', 'mlst_st', 'ct_typing_status', 'ct_reference_candidate', 'ct_ani', 'ct_ani_aligned_fraction', 'ct_mash_distance'], output)
    passed = [row for row in output if row['qc_status'] == 'PASS']
    lines = ['C. trachomatis reference-guided batch summary', f'Total input samples: {len(output)}',
             f'Consensus QC PASS: {len(passed)}', f'Bakta annotations complete: {sum(row["annotation_status"] == "COMPLETE" for row in output)}',
             f'Plasmids detected: {sum(row["plasmid_status"] == "detected" for row in output)}',
             f'Plasmid STs assigned: {sum(row.get("plasmid_mlst_status") == "ASSIGNED" for row in output)}',
             f'De novo assemblies: {sum(row["denovo_status"] == "ASSEMBLED" for row in output)}', 'Phylogeny: NOT_RUN']
    if passed:
        lengths = [int(row['total_length']) for row in passed]
        lines.append(f'PASS consensus length range: {min(lengths)} - {max(lengths)} bp; median {median(lengths)}')
    lines.extend(f'{row["sample"]}: {row["qc_status"]}; {row["qc_reason"]}; annotation {row["annotation_status"]}' for row in output)
    Path('ct_assembler_batch_summary.txt').write_text('\n'.join(lines) + '\n')
    Path('ct_assembler_summary_columns.txt').write_text('One row per input sample; blank means unavailable, zero is measured. Counts are individual reads, including both mates.\n'
        'CSV/TSV decimal measurements display two decimal places; integer counts and identifiers are unchanged. JSON metrics retain full precision.\n'
        'Coverage uses the final chromosome BAM, counts overlapping mates once and includes deletion support.\n'
        'called_genome_percent is called A/C/G/T bases divided by reference length, not mapped breadth; indels can change the ratio.\n'
        'n50 is FASTA-record N50; called_block_n50 is the N50 of contiguous A/C/G/T runs.\n'
        'host_filtered_reads counts reads after human-only Kraken2 filtering and before trimming; trimmed_reads is the retained post-trimming read count. scrubbed_reads counts taxon-extracted reads (blank if extraction disabled), and assembly_input_reads is the actual assembly input count. Plasmid/consensus mapping uses all host-filtered trimmed reads, preserving unclassified reads. Taxon extraction defaults to 813 plus descendants and ancestors, retaining conserved reads assigned above species level; broadly classified unrelated reads can also be retained. De novo contig metrics are separate from consensus metrics.\n'
        'Filtered variant counts describe read-supported calls on variant_reference; hybrid-reference polishing calls are separate.\n'
        'In hybrid mode, coverage and called-genome fractions use the sample hybrid reference, while ref_reference names the selected chromosome.\n'
        'Gap filling can recover shared-repeat sequence using contig evidence plus low-MAPQ reads; strict-MAPQ coverage is not redefined, and copy-specific variants remain unresolved.\n'
        'Optional assembly read correction/merging does not change the original trimmed reads used for mapping, variant calls or mixed-infection evidence.\n'
        'Chromosome orientation normalizes origin and strand before annotation. Rotation is relative to the input consensus after any reverse complement; indels still distinguish consensus coordinates from NC_000117.1 coordinates.\n'
        'plasmid_length is the exported consensus length including Ns; it does not establish recovery of an intact plasmid.\n'
        'Plasmid coverage selects one of two linearizations per reference position; evidence is never summed across mapping runs. Mapped fragments are coordinate-deduplicated when duplicate removal is enabled.\n'
        'Plasmid identification uses callable aligned SNP positions; indels and 20 bp flanks are excluded. Compatible candidates remain unresolved at unassessed positions; a match does not establish exact accession identity or chromosome strain.\n'
        'Plasmid MLST uses PubMLST scheme 40 (CHLAM0895-CHLAM0902); ST requires eight exact unambiguous registered alleles and a unique full profile. Partial/masked/ambiguous loci never assign an ST. Novel candidates and unregistered profiles are relative to the recorded database version/SHA256, not globally established novelty. Plasmid ST is independent of chromosome MLST or ompA genovar.\n'
        'Experimental ompA typing uses curated full coding sequences and independent read remapping to the final chromosome consensus. Assigned genovars require diagnostic read support; candidates and assigned genovars remain separate. The genotype columns mirror the read-verified ompA assignment. Mixed and mosaic statuses are screens requiring confirmation. L2c is a reported L2 reference variant.\n'
        'ANI aligned fraction refers to query fragments; genome reference matching is not independent strain confirmation.\n'
        'Bakta is gated by chromosome called fraction, not FASTA length or N50. Only well-supported plasmids are included.\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    p = sub.add_parser('prepare')
    for name in ['sample', 'consensus', 'raw-stats', 'trim-stats', 'coverage', 'fai', 'variants', 'aligned-count', 'final-count', 'settings']:
        p.add_argument('--' + name, required=True)
    p.add_argument('--plasmid-report')
    p.add_argument('--plasmid-consensus')
    b = sub.add_parser('batch')
    b.add_argument('--manifest', required=True)
    v = sub.add_parser('variant-metrics')
    for name in ['sample', 'coverage', 'mapped-count']:
        v.add_argument('--' + name, required=True)
    v.add_argument('--min-callable', type=float, required=True)
    args = parser.parse_args()
    {'prepare': prepare, 'batch': batch, 'variant-metrics': variant_metrics}[args.command](args)


if __name__ == '__main__':
    main()
