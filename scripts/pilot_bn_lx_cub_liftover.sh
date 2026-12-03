#!/bin/bash
#SBATCH -J bn_liftover
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_liftover_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_liftover_%j.e

# Add GRCr8 coordinates to the candidate table, not to the assembly VCF.
set -euo pipefail
module load samtools/1.16.1-gcc bcftools/1.19-gcc
export LC_ALL=C
[[ $# == 1 || $# == 2 ]] || { echo "Use: $0 INPUT_DIR [deepvariant|bcftools|concordant]" >&2; exit 1; }
D=$(realpath "$1")
SET=${2:-legacy_concordant}
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
STRAIN=${STRAIN:-BN_Lx_Cub}
ASM="$PROJECT/deepvariant/assembly_to_reads/$STRAIN/$STRAIN.pri.fa"
REF="$PROJECT/GRCr8.fa"
CHAIN="$PROJECT/deepvariant/segdup_removal/minimap2/$STRAIN.asm_to_ref.chain"
LIFT="$PROJECT/tools/conda/envs/liftover/bin/liftOver"
case "$SET" in
    legacy_concordant) VCF="$D/concordant_post_depth.deepvariant.vcf.gz"; DEPTH="$D/post_depth.tsv" ;;
    deepvariant|bcftools|concordant) VCF="$D/$SET.vcf.gz"; DEPTH="$D/$SET.depth.tsv" ;;
    *) echo "Unknown caller set: $SET" >&2; exit 1 ;;
esac
for f in "$ASM" "$ASM.fai" "$REF" "$REF.fai" "$CHAIN" "$VCF" "$DEPTH"; do
    [[ -s "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }
done
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_liftover_${SET}_${SLURM_JOB_ID:-local}.XXXXXX")
echo "Results: $OUT"
cd "$OUT"

# Validate the chain direction and lengths against both FASTA indexes.
awk 'FILENAME==ARGV[1]{asm[$1]=$2; next} FILENAME==ARGV[2]{ref[$1]=$2; next}
    $1=="chain" {
        if (!($3 in asm) || $4!=asm[$3] || $5!="+" || !($8 in ref) || $9!=ref[$8]) {
            print "Chain/FASTA mismatch: " $0 > "/dev/stderr"; exit 1
        }
    }' "$ASM.fai" "$REF.fai" "$CHAIN"

# BED6 preserves a stable ID and reports strand on liftOver. Keep all hits.
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$VCF" > assembly_keys.tsv
awk 'BEGIN{OFS="\t"} {print $1,$2-1,$2,"v"NR,0,"+"}' assembly_keys.tsv > candidates.bed
awk '{print $1 ":" $2 "-" $2}' assembly_keys.tsv > asm_regions.txt
for f in asm_bases.fa lifted.bed unmapped.bed; do : > "$f"; done
if [[ -s candidates.bed ]]; then
    samtools faidx -r asm_regions.txt "$ASM" > asm_bases.fa
    "$LIFT" -minMatch=1 -multiple -noSerial candidates.bed "$CHAIN" lifted.bed unmapped.bed
fi
awk '{print $1 ":" $3 "-" $3}' lifted.bed | sort -u > grcr8_regions.txt
: > grcr8_bases.fa
if [[ -s grcr8_regions.txt ]]; then samtools faidx -r grcr8_regions.txt "$REF" > grcr8_bases.fa; fi

python3 - "$STRAIN" "$DEPTH" "$SET" <<'PY'
from collections import Counter, defaultdict
from pathlib import Path
import csv
import re
import sys

strain, post_depth, caller_set = sys.argv[1:]

def single_bases(path):
    lines = Path(path).read_text().splitlines()
    assert len(lines) % 2 == 0
    bases = {}
    for name, base in zip(lines[::2], lines[1::2]):
        assert name.startswith('>') and len(base) == 1
        bases[name[1:]] = base.upper()
    return bases

hits = defaultdict(set)
for line in Path('lifted.bed').read_text().splitlines():
    chrom, start, end, site, _, strand = line.split('\t')
    assert int(end) - int(start) == 1 and strand in ('+', '-')
    hits[site].add((chrom, int(end), strand))
unmapped = {line.split()[3] for line in Path('unmapped.bed').read_text().splitlines() if not line.startswith('#')}
asm = single_bases('asm_bases.fa')
ref = single_bases('grcr8_bases.fa')
complement = str.maketrans('ACGT', 'TGCA')
counts = Counter()
with open(post_depth, newline='') as filtered:
    details = {}
    for row in csv.DictReader(filtered, delimiter='\t'):
        if caller_set == 'legacy_concordant' and row['support'] != 'both':
            continue
        key = tuple(row[k] for k in ('contig', 'pos1', 'ref', 'alt'))
        assert key not in details, f'Duplicate input: {key}'
        details[key] = (row.get('callers', 'DeepVariant,bcftools'), row['bam_depth'])

with open('candidate_calls.tsv', 'w') as table, open('grcr8_gene_targets.bed', 'w') as bed:
    writer = csv.writer(table, delimiter='\t', lineterminator='\n')
    writer.writerow(['variant_id', 'strain', 'contig', 'pos1', 'ref', 'alt', 'callers', 'bam_depth',
                     'grcr8_contig', 'grcr8_pos1', 'chain_strand', 'grcr8_base', 'grcr8_base_matches', 'mapping_status'])
    for i, line in enumerate(Path('assembly_keys.tsv').read_text().splitlines(), 1):
        contig, pos, a_ref, a_alt = line.split('\t')
        site = f'v{i}'
        assert asm[f'{contig}:{pos}-{pos}'] == a_ref, f'Assembly REF mismatch: {contig}:{pos}'
        targets = hits.pop(site, set())
        fields = ('.', '.', '.', '.', '.')
        if not targets:
            unmapped.remove(site)
            status = 'unmapped'
        elif len(targets) > 1:
            status = 'multiple'
        else:
            chrom, p, strand = targets.pop()
            base = ref[f'{chrom}:{p}-{p}']
            alleles = (a_ref, a_alt) if strand == '+' else (a_ref.translate(complement), a_alt.translate(complement))
            match = 'ref' if base == alleles[0] else 'alt' if base == alleles[1] else 'neither'
            fields = (chrom, p, strand, base, match)
            counts[f'unique_chain_hit_base_matches_{match}'] += 1
            counts['unique_chain_hit_reverse'] += strand == '-'
            if not re.fullmatch(r'grcr8#1#chr([1-9]|1[0-9]|20)', chrom):
                status = 'non_autosomal_target'
            elif match == 'neither':
                status = 'reference_base_mismatch'
            else:
                status = 'unique_autosomal'
                print(chrom, p-1, p, site, sep='\t', file=bed)
        counts[status] += 1
        counts['candidates'] += 1
        callers, depth = details.pop((contig, pos, a_ref, a_alt))
        writer.writerow([site, strain, contig, pos, a_ref, a_alt, callers, depth, *fields, status])
assert not (hits or unmapped or details), 'Input and liftOver keys did not reconcile'
with open('liftover_counts.tsv', 'w') as summary:
    print('metric\tcount', file=summary)
    for key in ('candidates', 'unique_autosomal', 'unmapped', 'multiple', 'non_autosomal_target',
                'reference_base_mismatch', 'unique_chain_hit_reverse', 'unique_chain_hit_base_matches_ref',
                'unique_chain_hit_base_matches_alt', 'unique_chain_hit_base_matches_neither'):
        print(key, counts[key], sep='\t', file=summary)
PY

# Assembly VCF retains every candidate, including ambiguous and unmapped hits.
cp "$VCF" "$STRAIN.autosomal_candidates.assembly.vcf.gz"
bcftools index "$STRAIN.autosomal_candidates.assembly.vcf.gz"
awk '1' liftover_counts.tsv
