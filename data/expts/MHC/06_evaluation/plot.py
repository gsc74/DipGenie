#!/usr/bin/env python3
"""Draw value-labelled bar charts from the validated MHC results and resource logs."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import LogFormatterMathtext, NullFormatter
import numpy as np
from qv_metrics import verify as verify_qv
from gene_metrics import verify as verify_genes
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'lib'))
from phasing_metrics import hamming_error


METHODS = ('DipGenie-v2', 'DipGenie-v1', 'VG', 'PanGenie', 'hifiasm')
COLORS = ('#0072B2', '#CC79A7', '#D55E00', '#009E73', '#454545')
SPECS = {
    'SNP_F1': ('SNP F1', 4, (0, 1.25), [0, .25, .5, .75, 1]),
    'SV_F1': ('SV F1', 4, (0, 1.25), [0, .25, .5, .75, 1]),
    'SER_percent': ('Switch error rate (%)', 2, (0, 19), [0, 5, 10, 15]),
    'Hamming_percent': ('Hamming error rate (%)', 2, (0, 63), [0, 10, 20, 30, 40, 50]),
    'phase_block_N50_Mb': ('Phase-block N50 (Mb)', 3, (0, 5.2), [0, 1, 2, 3, 4]),
    'QV': ('QV', 2, (0, 62), [0, 10, 20, 30, 40, 50]),
    'gene_identity_ge_99_9_percent': ('Gene copies (%) — 71 copies\nAlignment identity ≥99.9%', 2, (0, 125), [0, 25, 50, 75, 100]),
    'gene_full_length_ge_99_9_percent': ('Gene copies (%) — 71 copies\nFull-length alignment and identity ≥99.9%', 2, (0, 125), [0, 25, 50, 75, 100]),
    'gene_pair_identity_ge_99_9_percent': ('Genes with both copies passing (%) — 35 genes\nAlignment identity ≥99.9% for each copy', 2, (0, 125), [0, 25, 50, 75, 100]),
    'core_runtime_seconds': ('Core runtime (seconds; log scale)', 2, (.3, 100000), [1, 10, 100, 1000, 10000]),
    'peak_rss_gib': ('Peak memory (GiB; log scale)', 2, (.03, 3000), [.1, 1, 10, 100, 1000]),
}
TOTAL_DEPTHS = 'Total: Illumina 65.01×; HiFi 38.08×; Hi-C 57.50×.'
READS_NOTE = 'Inference methods use Illumina reads; hifiasm uses HiFi reads.'
IDENTITY_CLASSES = (
    ('perfect_identity', '100%', '#2166AC'),
    ('identity_99_9_to_100', '99.9–<100%', '#67A9CF'),
    ('identity_below_99_9', '<99.9%', '#FDAE61'),
    ('no_aligned_call', 'No call', '#D9D9D9'),
)


def mode_for(method, hic):
    return ('HiFi+HiC' if hic else 'HiFi') if method == 'hifiasm' else ('mixed' if hic else 'SR')


def labels(hic):
    return ('DipGenie v2', 'DipGenie v1 + HapCUT2' if hic else 'DipGenie v1',
            'VG + HapCUT2', 'PanGenie + HapCUT2', 'hifiasm')


def metric_value(row, metric, timing, qv, genes):
    if metric.startswith('gene_pair_'):
        key = metric.removeprefix('gene_pair_').removesuffix('_percent')
        return genes['paired_summary']['percent'][key] if genes['paired_summary'] is not None else None
    if metric.startswith('gene_'):
        key = metric.removeprefix('gene_').removesuffix('_percent')
        return genes['summary']['percent'][key] if genes['summary'] is not None else None
    if metric == 'core_runtime_seconds':
        return timing['elapsed_seconds']
    if metric == 'peak_rss_gib':
        return timing['peak_rss_gib']
    if metric in ('SNP_F1', 'SV_F1'):
        return row.get('metrics', {}).get(metric) if row['status'] == 'COMPLETE' else None
    if metric == 'QV':
        return qv['pair']['QV'] if qv['pair'] is not None else None
    sequence = row.get('sequence', {})
    if row.get('phase_not_evaluable') or sequence.get('phase_status') == 'NO_DISTINGUISHABLE_DIPLOID_PAIR':
        return None
    if metric == 'SER_percent':
        return sequence.get('SER', {}).get('percent')
    if metric == 'Hamming_percent':
        return hamming_error(sequence)['percent']
    n50 = sequence.get('phase_block_N50_bp')
    return n50 / 1e6 if n50 is not None else None


def bars(ax, metric, hic, rows, timings, qvs, genes, depths, exported):
    title, digits, limits, ticks = SPECS[metric]
    resource = metric in ('core_runtime_seconds', 'peak_rss_gib')
    if resource:
        ax.set_yscale('log')
    ax.set_ylim(*limits)
    if resource:
        ax.set_yticks(ticks)
        ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
        ax.yaxis.set_minor_formatter(NullFormatter())
    else:
        ax.set_yticks(ticks, [str(tick) for tick in ticks])
    width = .153
    positions = np.arange(len(depths))
    for i, (method, color) in enumerate(zip(METHODS, COLORS)):
        mode = mode_for(method, hic)
        for position, depth in zip(positions + (i - 2) * width, depths):
            key = method, mode, depth
            row = rows[key]
            value = metric_value(row, metric, timings[key], qvs[key], genes[key])
            label = 'NA' if value is None else '∞' if value == 'Inf' else f'{value:.{digits}f}'
            incomplete = resource and row['status'] != 'COMPLETE'
            if incomplete:
                label += '*'
            exported.append(dict(metric=metric, method=method, mode=mode, depth=depth,
                                 value=value, bar_label=label))
            if value == 'Inf' and metric == 'QV':
                ax.annotate('', (position, limits[1]*.9), (position, limits[1]*.8),
                            arrowprops=dict(arrowstyle='->', color=color, lw=2))
                ax.text(position, limits[1]*.92, label, ha='center', va='bottom', fontsize=13)
                continue
            if value is None:
                ax.annotate('NA', (position, 0), xytext=(0, 5),
                            textcoords='offset points', ha='center', va='bottom',
                            fontsize=11, rotation=90, color='#555555')
                continue
            if not math.isfinite(value) or value < 0 or (resource and value <= 0):
                raise ValueError(f'Invalid {metric} for {key}: {value}')
            ax.bar(position, value, width=width * .93, color=color, edgecolor='white',
                   linewidth=.45, hatch='///' if incomplete else None, zorder=3)
            ax.annotate(label, (position, value), xytext=(0, 4),
                        textcoords='offset points', ha='center', va='bottom',
                        fontsize=11.5, rotation=90, color='#252525')
    ax.set_xlim(-.55, len(depths) - .45)
    ax.set_xticks(positions, [d.replace('x', '×') for d in depths])
    ax.tick_params(axis='both', labelsize=12, length=3)
    ax.set_title(title, fontsize=15, pad=12, loc='left')
    ax.grid(axis='y', color='#DEDEDE', linewidth=.65)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['bottom', 'left']].set_color('#AAAAAA')


def legend_items(hic):
    return [Patch(facecolor=color, label=label) for color, label in zip(COLORS, labels(hic))]


def finish(fig, output, name):
    for suffix in ('svg', 'png'):
        metadata = {'Date': None} if suffix == 'svg' else {}
        path = output / f'{name}.{suffix}'
        fig.savefig(path, dpi=160, facecolor='white', metadata=metadata)
        if suffix == 'svg':
            path.write_text('\n'.join(line.rstrip() for line in path.read_text().splitlines())+'\n')
    plt.close(fig)


def plot_gene_identity(genes, depths, output, exported):
    """Show identity classes, combining matches below 99.9% and retaining missing calls."""
    fig = plt.figure(figsize=(14.5, 9.0))
    fig.suptitle('Gene alignment identity', x=.56, y=.985,
                 fontsize=18, fontweight='bold')
    fig.legend(handles=[Patch(facecolor=color, label=label)
                        for _, label, color in IDENTITY_CLASSES],
               title='Alignment identity', loc='upper center',
               bbox_to_anchor=(.56, .95), ncol=4, frameon=False,
               fontsize=12, title_fontsize=12)
    for row_index, hic in enumerate((False, True)):
        bottom = .535 - row_index*.365
        fig.text(.56, bottom+.285, 'With Hi-C' if hic else 'Without Hi-C',
                 ha='center', va='bottom', fontsize=16, fontweight='bold')
        for column, depth in enumerate(depths):
            ax = fig.add_axes([.205+column*.13, bottom, .115, .235])
            for i, method in enumerate(METHODS):
                mode = mode_for(method, hic)
                summary = genes[method, mode, depth]['summary']
                if summary is None:
                    ax.text(50, i, 'NA', ha='center', va='center', color='#555555')
                left = 0
                for key, _, color in IDENTITY_CLASSES:
                    count = (summary['counts']['identity_95_to_99_9']+
                             summary['counts']['identity_below_95']
                             if key == 'identity_below_99_9' else summary['counts'][key]) if summary else None
                    value = 100*count/summary['denominator'] if summary else None
                    exported.append(dict(metric='gene_'+key+'_percent', method=method,
                                         mode=mode, depth=depth, value=value,
                                         bar_label='NA' if value is None else f'{value:.2f}'))
                    if value is None:
                        continue
                    ax.barh(i, value, left=left, height=.69, color=color,
                            edgecolor='white', linewidth=.4, zorder=3)
                    if count >= 6:
                        ax.text(left+value/2, i, str(count), ha='center', va='center',
                                fontsize=10, color='white' if key == 'perfect_identity' else '#202020')
                    left += value
                assert summary is None or math.isclose(left, 100, abs_tol=1e-9)
            ax.set_xlim(0, 100)
            ax.set_ylim(4.6, -.6)
            ax.set_xticks([0, 50, 100])
            ax.set_yticks(range(len(METHODS)), labels(hic) if column == 0 else ['']*len(METHODS))
            ax.tick_params(axis='y', length=0, labelsize=11, pad=9)
            ax.tick_params(axis='x', length=3, labelsize=10)
            ax.set_title(depth.replace('x', '×'), fontsize=13, pad=10)
            ax.grid(axis='x', color='#DEDEDE', linewidth=.6)
            ax.set_axisbelow(True)
            ax.spines[['top', 'right', 'left']].set_visible(False)
            ax.spines['bottom'].set_color('#AAAAAA')
        if row_index == 1:
            fig.text(.59, bottom-.055, 'Gene copies (%)', ha='center', fontsize=12)
    fig.text(.59, .075, 'Columns show read depth. Each bar represents 71 Q100 gene copies; labels show counts ≥6.',
             ha='center', fontsize=11)
    fig.text(.59, .049, READS_NOTE+'  NA: no diploid output.', ha='center', fontsize=11)
    fig.text(.59, .023, TOTAL_DEPTHS, ha='center', fontsize=11)
    finish(fig, output, 'mhc_gene_identity')


def plot_gene_recovery(rows, timings, qvs, genes, depths, output, exported):
    fig = plt.figure(figsize=(14.5, 14.0))
    metrics = ('gene_identity_ge_99_9_percent', 'gene_full_length_ge_99_9_percent',
               'gene_pair_identity_ge_99_9_percent')
    for column, hic in enumerate((False, True)):
        left = .055 + column*.48
        fig.text(left+.215, .98, 'With Hi-C' if hic else 'Without Hi-C',
                 ha='center', va='top', fontsize=17, fontweight='bold')
        fig.legend(handles=legend_items(hic), loc='upper center',
                   bbox_to_anchor=(left+.215, .95), ncol=2, frameon=False,
                   fontsize=12, handlelength=1.2, columnspacing=1.3)
        for row_index, metric in enumerate(metrics):
            ax = fig.add_axes([left, .635-row_index*.27, .43, .195])
            bars(ax, metric, hic, rows, timings, qvs, genes, depths, exported)
            if row_index == 2:
                ax.set_xlabel('Read depth', labelpad=8)
    fig.text(.52, .046, 'Both copies must reach ≥99.9% identity in distinct assigned alignments.',
             ha='center', fontsize=11.5)
    fig.text(.52, .027, READS_NOTE+'  Higher percentages are better; NA: no diploid output.',
             ha='center', fontsize=11)
    fig.text(.52, .008, TOTAL_DEPTHS, ha='center', fontsize=11)
    finish(fig, output, 'mhc_gene_recovery')


def plot(benchmark, runtime, qv, genes, output, values_output=None):
    verify_qv(qv, benchmark)
    gene_data = verify_genes(genes, benchmark)
    data = json.loads(benchmark.read_text())
    times = json.loads(runtime.read_text())
    rows = {(r['method'], r['mode'], r['depth']): r for r in data['rows']}
    timings = {(r['method'], r['mode'], r['depth']): r for r in times['rows']}
    qvs = {(r['method'], r['mode'], r['depth']): r for r in json.loads(qv.read_text())['rows']}
    gene_rows = {(r['method'], r['mode'], r['depth']): r for r in gene_data['rows']}
    depths = data['depths']
    expected = {(method, mode_for(method, hic), depth)
                for method in METHODS for hic in (False, True) for depth in depths}
    assert set(rows) == set(timings) == set(qvs) == set(gene_rows) == expected
    assert len(rows) == len(data['rows']) == len(times['rows'])
    output.mkdir(parents=True, exist_ok=True)
    exported = []
    with plt.rc_context({'font.family': 'DejaVu Sans', 'font.size': 13,
                         'svg.fonttype': 'none', 'svg.hashsalt': 'mhc-bars'}):
        for name, metrics in [('mhc_accuracy', ('SNP_F1', 'SV_F1')),
                              ('mhc_phasing', ('SER_percent', 'Hamming_percent'))]:
            fig = plt.figure(figsize=(14.5, 11.5))
            for row_index, hic in enumerate((False, True)):
                top = .975 - row_index * .46
                fig.text(.52, top, 'With Hi-C' if hic else 'Without Hi-C',
                         ha='center', va='top', fontsize=17, fontweight='bold')
                fig.legend(handles=legend_items(hic), loc='upper center',
                           bbox_to_anchor=(.52, top - .035), ncol=5, frameon=False,
                           fontsize=12, handlelength=1.2, columnspacing=1.4)
                for column, metric in enumerate(metrics):
                    ax = fig.add_axes([.055 + column * .48, .585 - row_index * .46, .43, .285])
                    bars(ax, metric, hic, rows, timings, qvs, gene_rows, depths, exported)
                    if row_index == 1:
                        ax.set_xlabel('Read depth', labelpad=8)
            direction = {'mhc_accuracy': 'Higher F1 is better.',
                         'mhc_phasing': 'Lower error rates are better.'}[name]
            note = READS_NOTE
            fig.text(.52, .042, note + '  ' + direction, ha='center', fontsize=11.5)
            fig.text(.52, .018, TOTAL_DEPTHS + '  NA: result not evaluable.', ha='center', fontsize=11.5)
            finish(fig, output, name)

        plot_gene_recovery(rows, timings, qvs, gene_rows, depths, output, exported)
        plot_gene_identity(gene_rows, depths, output, exported)

        for name, metric in [('mhc_phase_block_n50', 'phase_block_N50_Mb'),
                             ('mhc_qv', 'QV')]:
            fig = plt.figure(figsize=(14.5, 7.2))
            for column, hic in enumerate((False, True)):
                left = .055 + column * .48
                ax = fig.add_axes([left, .31, .43, .51])
                bars(ax, metric, hic, rows, timings, qvs, gene_rows, depths, exported)
                fig.text(left + .215, .955, 'With Hi-C' if hic else 'Without Hi-C',
                         ha='center', va='top', fontsize=17, fontweight='bold')
                ax.set_xlabel('Read depth', labelpad=8)
                fig.legend(handles=legend_items(hic), loc='upper center',
                           bbox_to_anchor=(left + .215, .185), ncol=2, frameon=False,
                           fontsize=12, handlelength=1.2, columnspacing=1.3)
            note = {
                'QV': 'Q100 v1.1 chromosome 6 k-mers as the benchmark; higher is better. '
                      'NA: no diploid output at 2× HiFi.',
                'phase_block_N50_Mb': READS_NOTE + '  Higher phase-block N50 is better. '
                                      'NA: result not evaluable.',
            }[metric]
            fig.text(.52, .043, note, ha='center', fontsize=11)
            fig.text(.52, .015, TOTAL_DEPTHS, ha='center', fontsize=11)
            finish(fig, output, name)

        fig = plt.figure(figsize=(14.5, 11.5))
        for column, hic in enumerate((False, True)):
            left = .055 + column*.48
            fig.text(left+.215, .98, 'With Hi-C' if hic else 'Without Hi-C',
                     ha='center', va='top', fontsize=17, fontweight='bold')
            fig.legend(handles=legend_items(hic), loc='upper center',
                       bbox_to_anchor=(left+.215, .945), ncol=2, frameon=False,
                       fontsize=12, handlelength=1.2, columnspacing=1.3)
            for row_index, metric in enumerate(('core_runtime_seconds', 'peak_rss_gib')):
                ax = fig.add_axes([left, .55-row_index*.39, .43, .26])
                bars(ax, metric, hic, rows, timings, qvs, gene_rows, depths, exported)
                if row_index == 1:
                    ax.set_xlabel('Read depth', labelpad=8)
        fig.text(.52, .075, 'Measured inference/genotyping/assembly stages only; excludes external alignment, PAV and HapCUT2.',
                 ha='center', fontsize=11)
        fig.text(.52, .047, 'Memory is peak resident set size (RSS).  *No diploid output at 2× HiFi.',
                 ha='center', fontsize=11)
        fig.text(.52, .019, TOTAL_DEPTHS, ha='center', fontsize=11)
        finish(fig, output, 'mhc_runtime')

    if values_output is not None:
        values_output.parent.mkdir(parents=True, exist_ok=True)
        with values_output.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(exported[0]))
            writer.writeheader()
            writer.writerows(exported)
    print(f'Wrote seven SVG/PNG figures to {output}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--runtime', type=Path, required=True)
    parser.add_argument('--qv', type=Path, required=True)
    parser.add_argument('--genes', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--values-output', type=Path,
                        help='Optional numerical export in an external working directory')
    args = parser.parse_args()
    plot(args.input, args.runtime, args.qv, args.genes, args.output_dir, args.values_output)
