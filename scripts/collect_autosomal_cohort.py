#!/usr/bin/env python3
"""Validate and collect the 26-strain autosomal outputs. Requires bcftools on PATH."""
import argparse
import csv
from collections import Counter
from pathlib import Path
import subprocess

SETS = ('deepvariant', 'bcftools', 'concordant')
STAGES = ('initial', 'post_flagger', 'post_segdup', 'post_ab', 'post_repeat', 'post_depth')
KEY = ('contig', 'pos1', 'ref', 'alt')


def tsv(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def metrics(path):
    return {r['metric']: int(r['count']) for r in tsv(path)}


def write(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def sources(scratch, cohort, strain, caller):
    if strain == 'BN_Lx_Cub':
        lift_suffix, gene_suffix = {
            'deepvariant': ('NknEy9', '5P6rDS'),
            'bcftools': ('YIeLuI', 'ydpOnt'),
            'concordant': ('dL978l', 'eYVgYn'),
        }[caller]
        lift = scratch / f'BN_Lx_Cub_liftover_{caller}_local.{lift_suffix}'
        genes = scratch / f'BN_Lx_Cub_genes_local.{gene_suffix}'
        return lift, genes, lift / f'{strain}.autosomal_candidates.assembly.vcf.gz'
    run = (scratch / 'BXH6_CubMcwi_autosomal.JBJAAH' if strain == 'BXH6_CubMcwi' else cohort / strain)
    d = run / 'deliverables' / caller
    return d, d, d / 'candidates.assembly.vcf.gz'


def collect(scratch, cohort, output):
    strains = ['BN_Lx_Cub', 'BXH6_CubMcwi', *(cohort / 'strains.txt').read_text().splitlines()]
    assert len(strains) == len(set(strains)) == 26, 'Expected 26 distinct strains'
    waterfall, depth, sets, files = [], [], [], []
    calls = {name: [] for name in SETS}
    genes = {name: [] for name in SETS}
    for strain in strains:
        if strain == 'BN_Lx_Cub':
            water_file = scratch / 'BN_Lx_Cub_caller_sets.ULsvmG/caller_waterfall.tsv'
            depth_file = scratch / 'BN_Lx_Cub_depth_6721109.lh4QLS/depth_summary.tsv'
        else:
            run = (scratch / 'BXH6_CubMcwi_autosomal.JBJAAH' if strain == 'BXH6_CubMcwi' else cohort / strain)
            water_file = run / 'deliverables/caller_waterfall.tsv'
            depth_file = run / 'deliverables/depth_summary.tsv'
        w = tsv(water_file)
        assert tuple(row['stage'] for row in w) == STAGES, strain
        previous = None
        for row in w:
            dv, bc, both, dvo, bco = (int(row[k]) for k in (*SETS[:2], 'both', 'deepvariant_only', 'bcftools_only'))
            assert dv == both + dvo and bc == both + bco and min(dv, bc, both, dvo, bco) >= 0, (strain, row)
            if previous is not None:
                assert all(a <= b for a, b in zip((dv, bc, both), previous)), (strain, row)
            previous = (dv, bc, both)
            waterfall.append({'strain': strain, **row})
        d, = tsv(depth_file)
        callable_bp = int(d['depth_callable_bp'])
        assert 0 < callable_bp == int(d['unmasked_bp']) - int(d['low_depth_bp']) - int(d['high_depth_bp']), strain
        depth.append({'strain': strain, **d})

        keys_by_set = {}
        for caller, n in zip(SETS, previous):
            lift, gene_dir, vcf = sources(scratch, cohort, strain, caller)
            variants = tsv(lift / 'candidate_calls.tsv')
            ids = {r['variant_id']: r for r in variants}
            keys = {tuple(r[k] for k in KEY): r['callers'] for r in variants}
            assert len(variants) == len(ids) == len(keys) == n, (strain, caller)
            assert all(r['strain'] == strain for r in variants), (strain, caller)
            keys_by_set[caller] = keys
            indexed_n = subprocess.check_output(['bcftools', 'index', '-n', str(vcf)], text=True)
            records = subprocess.check_output(['bcftools', 'query', '-f', '%CHROM\t%POS\t%REF\t%ALT\n', str(vcf)], text=True)
            assert int(indexed_n) == n and {tuple(line.split('\t')) for line in records.splitlines()} == set(keys), (strain, caller)

            l = metrics(lift / 'liftover_counts.tsv')
            status = Counter(r['mapping_status'] for r in variants)
            status_names = ('unique_autosomal', 'unmapped', 'multiple', 'non_autosomal_target', 'reference_base_mismatch')
            assert l['candidates'] == sum(l[k] for k in status_names) == n, (strain, caller)
            assert all(status[k] == l[k] for k in status_names), (strain, caller)
            overlaps = tsv(gene_dir / 'candidate_gene_overlaps.tsv')
            gene_rows = tsv(gene_dir / 'overlapping_genes.tsv')
            g = metrics(gene_dir / 'gene_overlap_counts.tsv')
            pairs = set()
            for r in overlaps:
                v = ids[r['variant_id']]
                assert v['mapping_status'] == 'unique_autosomal' and all(r[k] == v[k] for k in ('strain', *KEY, 'grcr8_contig', 'grcr8_pos1')), (strain, caller, v)
                assert int(r['gene_start1']) <= int(v['grcr8_pos1']) <= int(r['gene_end1']), (strain, caller, r)
                pairs.add((r['variant_id'], r['gff_gene_id']))
            gene_counts = Counter(gene for _, gene in pairs)
            assert len(pairs) == len(overlaps) == g['candidate_gene_pairs'], (strain, caller)
            assert len({v for v, _ in pairs}) == g['candidates_overlapping_genes'], (strain, caller)
            assert g['unique_mapped_candidates'] == l['unique_autosomal'], (strain, caller)
            assert len(gene_rows) == len(gene_counts) == g['unique_overlapping_genes'], (strain, caller)
            assert gene_counts == {r['gff_gene_id']: int(r['unique_candidates']) for r in gene_rows}, (strain, caller)

            calls[caller].extend(variants)
            genes[caller].extend({'strain': strain, **r} for r in gene_rows)
            files.append({'strain': strain, 'set': caller, 'assembly_vcf': str(vcf), 'index': f'{vcf}.csi'})
            sets.append({'strain': strain, 'set': caller, 'candidates': n, 'depth_callable_bp': callable_bp,
                         'candidates_per_callable_mb': f'{n * 1_000_000 / callable_bp:.6f}',
                         **{k: l[k] for k in status_names},
                         **{k: g[k] for k in ('candidates_overlapping_genes', 'candidate_gene_pairs', 'unique_overlapping_genes')}})
        dv, bc, both = (keys_by_set[name] for name in SETS)
        assert set(dv) & set(bc) == set(both), strain
        assert all(label == ('DeepVariant,bcftools' if key in both else 'DeepVariant') for key, label in dv.items()), strain
        assert all(label == ('DeepVariant,bcftools' if key in both else 'bcftools') for key, label in bc.items()), strain
        assert set(both.values()) <= {'DeepVariant,bcftools'}, strain
        print(f'{strain}: {len(dv)} DeepVariant, {len(bc)} bcftools, {len(both)} concordant')

    output.mkdir(parents=True, exist_ok=False)
    write(output / 'caller_waterfall.tsv', waterfall)
    write(output / 'depth_summary.tsv', depth)
    write(output / 'per_strain_call_sets.tsv', sets)
    write(output / 'assembly_vcf_manifest.tsv', files)
    for caller in SETS:
        write(output / f'{caller}_candidates.tsv', calls[caller])
        write(output / f'{caller}_overlapping_genes.tsv', genes[caller])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cohort', type=Path, help='Scratch directory for the 24-strain array')
    parser.add_argument('output', type=Path, help='New output directory')
    args = parser.parse_args()
    cohort = args.cohort.resolve()
    collect(cohort.parent, cohort, args.output)
