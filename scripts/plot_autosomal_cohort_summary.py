#!/usr/bin/env python3
"""Plot cohort filter counts and per-strain autosomal candidate rates."""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter


def rows(path):
    with path.open(newline='') as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def main(data, output):
    callers = ('deepvariant', 'bcftools', 'concordant')
    labels = ('DeepVariant (primary)', 'bcftools', 'Concordant')
    colors = ('#0072B2', '#D55E00', '#009E73')
    markers = ('o', '^', 's')
    stages = ('initial', 'post_flagger', 'post_segdup', 'post_ab', 'post_repeat', 'post_depth')
    stages_labels = ('PASS', 'Flagger', 'Segdup', 'Allele\nbalance', 'RepeatMasker', 'Depth')
    counts = defaultdict(Counter)
    for row in rows(data / 'caller_waterfall.tsv'):
        for caller in callers:
            counts[row['stage']][caller] += int(row['both' if caller == 'concordant' else caller])
    rates = defaultdict(dict)
    for row in rows(data / 'per_strain_call_sets.tsv'):
        rates[row['strain']][row['set']] = float(row['candidates_per_callable_mb'])
    strains = sorted(rates, key=lambda s: (rates[s]['deepvariant'], s), reverse=True)

    plt.rcParams.update({'font.size': 9, 'pdf.fonttype': 42, 'axes.spines.top': False,
                         'axes.spines.right': False, 'axes.labelcolor': '#222222'})
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.4, 7.1), width_ratios=(1.18, 1))
    fig.subplots_adjust(left=.17, right=.97, bottom=.11, top=.86, wspace=.35)
    fig.suptitle('Autosomal heterozygous SNP candidates in 26 inbred rat strains', fontsize=13, weight='bold', y=.98)
    y = list(range(len(strains)))
    for caller, label, color, marker, offset in zip(callers, labels, colors, markers, (-.23, 0, .23)):
        left.scatter([rates[s][caller] for s in strains], [i + offset for i in y],
                     label=label, s=15, marker=marker, color=color, linewidths=0, zorder=3)
        right.plot(range(len(stages)), [counts[s][caller] for s in stages],
                   color=color, marker=marker, ms=4, lw=1.35, zorder=3)
    left.set_yticks(y, strains, fontsize=8)
    left.set_ylim(len(strains)-.45, -.65)
    left.set_xscale('log')
    left.set_xlim(.047, 9)
    left.set_xticks([.05, .1, .2, .5, 1, 2, 5], ['0.05', '0.1', '0.2', '0.5', '1', '2', '5'])
    left.set_title('A   Post-filter rate by strain', loc='left', fontsize=10, weight='bold', pad=9)
    left.set_xlabel('Candidates per depth-callable Mb (log scale)')
    left.grid(axis='x', color='#dddddd', linewidth=.6)
    left.tick_params(axis='y', length=0)

    right.set_yscale('log')
    right.set_ylim(11500, 450000)
    right.set_yticks([20000, 50000, 100000, 200000, 400000])
    right.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f'{value/1000:g}k'))
    right.yaxis.set_minor_formatter(NullFormatter())
    right.set_xticks(range(len(stages)), stages_labels, rotation=35, ha='right', fontsize=8)
    right.set_title('B   Cohort counts after each filter', loc='left', fontsize=10, weight='bold', pad=9)
    right.set_ylabel('Candidates summed over strains (log scale)')
    right.grid(axis='y', color='#dddddd', linewidth=.6)
    fig.legend(*left.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(.55, .934),
               ncol=3, frameon=False)
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output.with_suffix('.pdf'))
    fig.savefig(output.with_suffix('.png'), dpi=300)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    parser.add_argument('output', type=Path, help='Output path without extension')
    args = parser.parse_args()
    main(args.data, args.output)
