#!/usr/bin/env python3
"""Refresh the article's figures, a separate numerical table, and the CSV export."""
import argparse
import csv
import json
import re
import sys
from pathlib import Path
from qv_metrics import verify as verify_qv
from gene_metrics import verify as verify_genes
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from phasing_metrics import hamming_error


SERIES = [
    ('DipGenie-v2', 'SR', 'DipGenie v2', 'Illumina'),
    ('DipGenie-v1', 'SR', 'DipGenie v1', 'Illumina'),
    ('VG', 'SR', 'VG + HapCUT2', 'Illumina'),
    ('PanGenie', 'SR', 'PanGenie + HapCUT2', 'Illumina'),
    ('hifiasm', 'HiFi', 'hifiasm', 'HiFi'),
    ('DipGenie-v2', 'mixed', 'DipGenie v2', 'Illumina + Hi-C'),
    ('DipGenie-v1', 'mixed', 'DipGenie v1 + HapCUT2', 'Illumina + Hi-C'),
    ('VG', 'mixed', 'VG + HapCUT2', 'Illumina + Hi-C'),
    ('PanGenie', 'mixed', 'PanGenie + HapCUT2', 'Illumina + Hi-C'),
    ('hifiasm', 'HiFi+HiC', 'hifiasm', 'HiFi + Hi-C'),
]


def fmt(value, digits=4):
    return 'NA' if value is None else 'Inf' if value == 'Inf' else f'{value:.{digits}f}'


FIGURES = '''[![SNP and SV F1 across read depths, with and without Hi-C](figures/mhc_accuracy.png)](figures/mhc_accuracy.svg)

**Figure 1. Variant calling accuracy.** We compare SNP F1 (left) and SV F1 (right) without Hi-C (top) and with Hi-C (bottom). Higher values indicate better accuracy. The inference methods use Illumina reads; hifiasm uses HiFi reads. Total uses all available reads for each input type and is not a matched-read-depth comparison. At 2× HiFi alone, hifiasm does not return both haplotypes, so F1 is marked NA.

[![Switch and Hamming error rates across read depths](figures/mhc_phasing.png)](figures/mhc_phasing.svg)

**Figure 2. Phasing error.** We compare switch error rate (left) and Hamming error rate (right), without Hi-C (top) and with Hi-C (bottom). Both rates are percentages. Lower values indicate fewer errors. We evaluate Hamming error rate across each output haplotype. VG + HapCUT2 at 2× has no evaluable diploid phase assignment; hifiasm at 2× HiFi alone has no diploid output. We mark their unavailable phasing metrics NA.

[![Phase-block N50 across read depths, with and without Hi-C](figures/mhc_phase_block_n50.png)](figures/mhc_phase_block_n50.svg)

**Figure 3. Phase-block N50 without Hi-C (left) and with Hi-C (right).** We calculate N50 from phase blocks defined using parental-specific markers from the T2T HG002 Q100 v1.1 assembly, with the same Merqury parameters for every method. Higher values indicate longer phase blocks. N50 measures block length; Figure 2 separately reports switch and Hamming error rates.

[![Recovery of individual gene copies and both copies of a gene, without and with Hi-C](figures/mhc_gene_recovery.png)](figures/mhc_gene_recovery.svg)

**Figure 4. Gene recovery without Hi-C (left) and with Hi-C (right).** The top row scores individual copies at ≥99.9% alignment identity; the middle row additionally requires an alignment spanning both entire annotated sequences. Both rows use all 71 annotated gene copies from the T2T HG002 Q100 v1.1 assembly. The bottom row counts a gene only when both assigned copies reach ≥99.9% identity, using the 35 genes with one maternal and one paternal Q100 annotation. HLA-DRB4 was annotated on only one Q100 haplotype and counts toward the per-copy results but not the two-copy comparison. Missing matches fail the relevant criterion. Matching is independent for each gene, so recovery does not establish assignment to the correct output haplotype or phase between genes. Full-length alignment is sensitive to annotation boundaries. The hifiasm 2× HiFi-only run has no diploid output and is marked NA.

@@GENE_PAIR_TABLE@@

[![Gene alignment identity classes without and with Hi-C](figures/mhc_gene_identity.png)](figures/mhc_gene_identity.svg)

**Figure 5. Gene alignment identity without Hi-C (top) and with Hi-C (bottom).** Colors distinguish 100%, 99.9–<100% and <99.9% identity, plus no call. We follow [Mishra et al.](https://doi.org/10.64898/2026.11.15.766871) and combine their two classes below 99.9%. Columns show read depth; each bar partitions the 71 annotated Q100 gene copies. The horizontal axis gives percentages, while labels show counts for classes containing at least six copies. No call denotes a copy without an assigned alignment; NA denotes no diploid output. Identity describes aligned bases and does not require a full-length match; Figure 4 reports that additional criterion.

[![Sequence QV across read depths, with and without Hi-C](figures/mhc_qv.png)](figures/mhc_qv.svg)

**Figure 6. Sequence quality value (QV) without Hi-C (left) and with Hi-C (right).** We estimate QV using canonical 31-mers from both maternal and paternal chromosome 6 sequences of the T2T HG002 Q100 v1.1 assembly as the benchmark for every method and depth. We count output k-mer occurrences absent from both benchmark haplotypes and combine the counts across both outputs before calculating QV. Higher QV indicates a lower estimated sequence error rate. Completeness and phasing are evaluated separately. The hifiasm 2× HiFi-only run has no diploid output and is marked NA.

[![Processing time and peak memory across read depths, without and with Hi-C](figures/mhc_runtime.png)](figures/mhc_runtime.svg)

**Figure 7. Processing time and peak memory without Hi-C (left) and with Hi-C (right).** We show wall-clock time in seconds (top) and peak resident set size in GiB (bottom), both on logarithmic scales. We measure joint inference for DipGenie, k-mer counting and haplotype sampling for VG, genotyping for PanGenie, or assembly for hifiasm, using 64 physical cores. For sequential stages, we sum elapsed times and take the maximum peak RSS. External alignment, PAV calling, HapCUT2 phasing, panel construction, reference indexing, read preparation and evaluation are excluded. The Hi-C pipelines reuse the Illumina-only inference/genotyping runs for DipGenie v1, VG and PanGenie. Hatched bars mark hifiasm's 2× HiFi run without diploid output. These measurements describe the specified stages, not the complete pipelines.
'''


def gene_pair_table(gene_rows):
    lines = [
        '**Table 1. Gene recovery at Total read depth with Hi-C.** Each alignment must have ≥99.9% identity. We report individual copies and genes for which both copies pass, applying the same matching and scoring procedure to every method. Total uses different available read depths for Illumina and HiFi.',
        '',
        '| Method | Gene copies (out of 71) | Genes with both copies passing (out of 35) |',
        '|---|---:|---:|',
    ]
    for method, mode, name, _ in SERIES:
        if mode not in ('mixed', 'HiFi+HiC'):
            continue
        row = gene_rows[method, mode, 'Total']
        cells = []
        for field in ('summary', 'paired_summary'):
            summary = row[field]
            cells.append(f"{summary['counts']['identity_ge_99_9']}/{summary['denominator']} "
                         f"({summary['percent']['identity_ge_99_9']:.2f}%)")
        lines.append('| '+f'`{name}`'+' | '+' | '.join(cells)+' |')
    return '\n'.join(lines)


def generate(path, blog, qv, genes):
    verify_qv(qv, path)
    gene_data = verify_genes(genes, path)
    gene_rows = {(r['method'], r['mode'], r['depth']): r for r in gene_data['rows']}
    qvs = {(r['method'], r['mode'], r['depth']): r for r in json.loads(qv.read_text())['rows']}
    data = json.loads(path.read_text())
    rows, depths = data['rows'], data['depths']
    index = {(r['method'], r['mode'], r['depth']): r for r in rows}
    assert len(index) == len(rows) == len(SERIES) * len(depths)
    assert set(index) == {(method, mode, depth)
                         for method, mode, _, _ in SERIES for depth in depths}
    assert all(r['status'] != 'PENDING' for r in rows), 'Complete the results before reporting'
    table = [
        '| Read depth | Method | Reads | SNP F1 | SV F1 | SER (%) | Hamming error (%) | Phase-block N50 (Mb) | Gene copies ≥99.9% identity (%) | Full-length gene copies ≥99.9% identity (%) | Genes with both copies ≥99.9% identity (%) | QV |',
        '|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|',
    ]
    for depth in depths:
        label = depth.replace('x', '×')
        for method, mode, name, reads in SERIES:
            row = index[method, mode, depth]
            metrics = row.get('metrics', {})
            sequence = row.get('sequence', {})
            assert row['status'] != 'COMPLETE' or sequence, (method, mode, depth)
            phase_na = (row.get('phase_not_evaluable') or
                        sequence.get('phase_status') == 'NO_DISTINGUISHABLE_DIPLOID_PAIR')
            ser = None if phase_na else sequence.get('SER', {}).get('percent')
            hamming = None if phase_na else hamming_error(sequence)['percent']
            n50 = None if phase_na else sequence.get('phase_block_N50_bp')
            pair = qvs[method, mode, depth]['pair']
            gene = gene_rows[method, mode, depth]['summary']
            gene_pair = gene_rows[method, mode, depth]['paired_summary']
            cells = [label, f'`{name}`', reads,
                     fmt(metrics.get('SNP_F1')), fmt(metrics.get('SV_F1')),
                     fmt(ser, 2), fmt(hamming, 2),
                     fmt(n50 / 1e6 if n50 is not None else None, 3),
                     fmt(gene['percent']['identity_ge_99_9'] if gene else None, 2),
                     fmt(gene['percent']['full_length_ge_99_9'] if gene else None, 2),
                     fmt(gene_pair['percent']['identity_ge_99_9'] if gene_pair else None, 2),
                     fmt(pair['QV'] if pair else None, 2)]
            table.append('| ' + ' | '.join(cells) + ' |')
    notes = ('At 2×, hifiasm with HiFi alone did not return both haplotypes. '
             'VG + HapCUT2 at 2× has no evaluable diploid phase assignment. '
             'Their unavailable metrics are marked NA.')
    path.with_name('summary.md').write_text(
        '# HG002 MHC numerical results\n\n'
        'The MHC results article presents these values as figures. '
        'Gene recovery, QV, SER and Hamming error rate use the HG002 Q100 v1.1 chromosome 6 assemblies as the benchmark. '
        'Gene-copy percentages use 71 annotations; the both-copy criterion uses 35 genes with one maternal and one paternal Q100 annotation. '
        'Missing matches fail. Full-length requires one alignment spanning both complete annotated sequences. '
        'NA means not evaluable. '
        'Total denotes 65.01× Illumina, 38.08× HiFi and 57.50× Hi-C.\n\n'
        + '\n'.join(table) + '\n\n' + notes + '\n')
    content = blog.read_text()
    figures = FIGURES.replace('@@GENE_PAIR_TABLE@@', gene_pair_table(gene_rows))
    if '<!-- BEGIN GENERATED FIGURE 1 -->' in content:
        blocks = re.split(r'(?=^\[!\[)', figures.strip(), flags=re.MULTILINE)
        blocks = [block.strip() for block in blocks if block.strip()]
        assert len(blocks) == 7
        for number, block in enumerate(blocks, 1):
            start = f'<!-- BEGIN GENERATED FIGURE {number} -->'
            end = f'<!-- END GENERATED FIGURE {number} -->'
            assert content.count(start) == content.count(end) == 1
            a, b = content.index(start) + len(start), content.index(end)
            content = content[:a] + '\n' + block + '\n' + content[b:]
    else:
        start, end = '<!-- BEGIN GENERATED RESULTS -->', '<!-- END GENERATED RESULTS -->'
        a, b = content.index(start) + len(start), content.index(end)
        content = content[:a] + '\n' + figures + content[b:]
    blog.write_text(content)

    flat=[]
    for row in rows:
        m=row.get('metrics',{});s=row.get('sequence',{});p=m.get('phasing',{})
        q=qvs[row['method'],row['mode'],row['depth']]['pair']
        g=gene_rows[row['method'],row['mode'],row['depth']]['summary']
        gp=gene_rows[row['method'],row['mode'],row['depth']]['paired_summary']
        flat.append(dict(method=row['method'],mode=row['mode'],depth=row['depth'],status=row['status'],
            R=row.get('R'),retained_paths=row.get('panel_paths'),
            SNP_F1=m.get('SNP_F1'),SV_F1=m.get('SV_F1'),
            masked_SER_percent=None if row.get('phase_not_evaluable') else p.get('SER',{}).get('percent'),
            masked_Hamming_percent=None if row.get('phase_not_evaluable') else p.get('Hamming',{}).get('percent'),
            native_SER_percent=s.get('SER',{}).get('percent'),native_per_contig_Hamming_percent=s.get('per_contig_hapmer_mismatch',{}).get('percent'),
            native_Hamming_percent=None if row.get('phase_not_evaluable') else hamming_error(s)['percent'],
            contig_N50_bp=s.get('contig_N50_bp'),contig_NG50_bp=s.get('contig_NG50_bp'),
            phase_block_N50_bp=s.get('phase_block_N50_bp'),phase_block_NG50_bp=s.get('phase_block_NG50_bp'),
            hap1_reference_coverage_percent=s.get('MHC_aligned_reference_percent',{}).get('1'),
            hap2_reference_coverage_percent=s.get('MHC_aligned_reference_percent',{}).get('2'),
            gene_identity_ge_99_9_percent=g['percent']['identity_ge_99_9'] if g else None,
            gene_full_length_ge_99_9_percent=g['percent']['full_length_ge_99_9'] if g else None,
            gene_truth_copies=g['denominator'] if g else None,
            gene_pair_identity_ge_99_9_percent=gp['percent']['identity_ge_99_9'] if gp else None,
            gene_pair_full_length_ge_99_9_percent=gp['percent']['full_length_ge_99_9'] if gp else None,
            gene_pair_truth_genes=gp['denominator'] if gp else None,
            QV=q['QV'] if q else None,
            QV_error_kmer_occurrences=q['error_kmer_occurrences'] if q else None,
            QV_total_kmer_occurrences=q['total_kmer_occurrences'] if q else None))
    with path.with_suffix('.csv').open('w') as out:
        writer=csv.DictWriter(out,fieldnames=list(flat[0]));writer.writeheader();writer.writerows(flat)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--blog', type=Path, required=True)
    parser.add_argument('--qv', type=Path, required=True)
    parser.add_argument('--genes', type=Path, required=True)
    args = parser.parse_args()
    generate(args.input, args.blog, args.qv, args.genes)
