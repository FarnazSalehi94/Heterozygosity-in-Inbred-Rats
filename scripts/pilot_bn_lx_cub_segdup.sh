#!/bin/bash
#SBATCH -J bn_segdup
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=24
#SBATCH --mem=88G
#SBATCH --time=24:00:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_segdup_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_segdup_%j.e

# Generate a whole-primary-assembly SD mask, then apply Flagger and SD in contig space.
set -euo pipefail
module load bedtools2/2.30.0
export LC_ALL=C

if [[ $# != 1 ]] || [[ $1 != --smoke && -z ${SLURM_JOB_ID:-} ]]; then
    echo "Use sbatch $0 CALLER_PILOT_DIR or bash $0 --smoke" >&2
    exit 1
fi

STRAIN=${STRAIN:-BN_Lx_Cub}
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
MINIMAP2=${MINIMAP2:-$PROJECT/tools/minimap2/minimap2}
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_segdup_${SLURM_JOB_ID:-smoke}.XXXXXX")
echo "Results: $OUT"

if [[ $1 == --smoke ]]; then
    module load samtools/1.16.1-gcc
    FA="$OUT/test.fa"
    FLAGGER="$OUT/test.flagger.bed"
    TARGET="$OUT/test.targets.bed"
    SUPPORT="$OUT/test.caller_support.tsv"
    # Two copies on one contig, a third on another, a single c/d pair,
    # and an unrelated contig.
    python3 - "$FA" <<'PY'
from pathlib import Path
import random
import sys
r = random.Random(78)
def dna(n):
    return ''.join(r.choices('ACGT', k=n))
dup = dna(3000)
single_pair = dna(2000)
Path(sys.argv[1]).write_text(f'>a\n{dna(1000)}{dup}{dna(4000)}{dup}{dna(1000)}\n'
                            f'>b\n{dna(1000)}{dup}{dna(1000)}\n'
                            f'>c\n{dna(800)}{single_pair}{dna(800)}\n'
                            f'>d\n{dna(800)}{single_pair}{dna(800)}\n>unique\n{dna(6000)}\n')
PY
    samtools faidx "$FA"
    awk 'BEGIN{OFS="\t"} {print $1,0,$2}' "$FA.fai" > "$TARGET"
    printf 'unique\t0\t10\tErr\n' > "$FLAGGER"
    printf 'strain\tcontig\tpos1\tref\talt\tsupport\n' > "$SUPPORT"
    printf 'test\ta\t2000\tA\tC\tboth\ntest\ta\t9000\tA\tC\tdeepvariant_only\ntest\tb\t2000\tA\tC\tbcftools_only\ntest\tunique\t5\tA\tC\tboth\ntest\tunique\t100\tA\tC\tboth\n' >> "$SUPPORT"
else
    DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
    FA="$DIR/$STRAIN.pri.fa"
    FLAGGER="$DIR/${STRAIN}_hmm_flagger_outputs/${STRAIN}_final_flagger_prediction.bed"
    TARGET="$1/autosomes.bed"
    SUPPORT="$1/caller_support.tsv"
fi
for file in "$FA" "$FA.fai" "$FLAGGER" "$TARGET" "$SUPPORT"; do
    [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done

# Fail on unknown contigs or invalid intervals rather than silently losing overlaps.
check_bed() {
    awk 'FILENAME==ARGV[1]{len[$1]=$2; next}
         !($1 in len) || $2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/ || $2>=$3 || $3>len[$1] {
             print "Invalid BED interval in " FILENAME ": " $0 > "/dev/stderr"; bad=1; exit
         } END{exit bad+0}' "$FA.fai" "$1"
}
sort_bed() { sort -S 4G -T "$OUT" -k1,1 -k2,2n -k3,3n "$@"; }

# Reuse the existing HMM-Flagger predictions and exclude Err/Dup/Col only.
awk 'BEGIN{OFS="\t"} $4=="Err" || $4=="Dup" || $4=="Col" {print $1,$2,$3}' "$FLAGGER" \
    | sort_bed | bedtools merge -i - > "$OUT/flagger.bed"
[[ -s "$OUT/flagger.bed" ]] || { echo 'No Flagger error intervals found' >&2; exit 1; }
check_bed "$OUT/flagger.bed"
check_bed "$TARGET"

# -X drops self-diagonal seeds and redundant reciprocal mappings. As a second
# guard discard same-strand exact self intervals in the PAF. Keep ≥90% identity
# and ≥1 kb alignment block length (PAF columns 10/11 and 11, respectively).
# Save compact alignment pairs instead of the full PAF with CIGAR strings.
echo 'Self-aligning the whole primary assembly with minimap2 asm20 -X'
"$MINIMAP2" -t "${SLURM_CPUS_PER_TASK:-2}" -cx asm20 -X "$FA" "$FA" 2> "$OUT/minimap2.log" \
    | awk 'BEGIN{OFS="\t"} $11>=1000 && 10*$10>=9*$11 &&
            !($1==$6 && $5=="+" && $3==$8 && $4==$9) {print $1,$3,$4,$6,$8,$9,$5,$10,$11}' \
    > "$OUT/segdup_pairs.tsv"
[[ -s "$OUT/segdup_pairs.tsv" ]] || { echo 'No qualifying self-alignment pairs found' >&2; exit 1; }
# Union both copies: every base with >=1 qualifying off-diagonal alignment.
awk 'BEGIN{OFS="\t"} {print $1,$2,$3; print $4,$5,$6}' "$OUT/segdup_pairs.tsv" \
    | sort_bed | bedtools merge -i - > "$OUT/segdup.bed"
check_bed "$OUT/segdup.bed"

# Apply masks serially to exact-allele keys. Retain the caller support category.
awk 'BEGIN{FS=OFS="\t"} NR>1 {print $2,$3-1,$3,$1,$4,$5,$6}' "$SUPPORT" \
    | sort_bed > "$OUT/initial.bed"
check_bed "$OUT/initial.bed"
bedtools intersect -v -sorted -a "$OUT/initial.bed" -b "$OUT/flagger.bed" > "$OUT/post_flagger.bed"
bedtools intersect -v -sorted -a "$OUT/post_flagger.bed" -b "$OUT/segdup.bed" > "$OUT/post_segdup.bed"

printf 'stage\tdeepvariant\tbcftools\tboth\tdeepvariant_only\tbcftools_only\n' > "$OUT/filter_counts.tsv"
for stage in initial post_flagger post_segdup; do
    awk -v stage="$stage" 'BEGIN{OFS="\t"} {n[$7]++} END{b=n["both"]+0; d=n["deepvariant_only"]+0; c=n["bcftools_only"]+0;
        print stage,b+d,b+c,b,d,c}' "$OUT/$stage.bed" >> "$OUT/filter_counts.tsv"
done
# Report bases covered by masks, not callable bases. Count overlaps only once.
sort_bed < "$TARGET" > "$OUT/targets.sorted.bed"
sort_bed "$OUT/flagger.bed" "$OUT/segdup.bed" | bedtools merge -i - > "$OUT/combined_masks.bed"
{
    printf 'mask\tassembly_bp\tautosomal_target_bp\n'
    for mask in flagger segdup combined_masks; do
        bedtools intersect -wo -sorted -a "$OUT/$mask.bed" -b "$OUT/targets.sorted.bed" \
            | awk -v mask="$mask" 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{all+=$3-$2;next} {target+=$NF}
                END{printf "%s\t%.0f\t%.0f\n",mask,all,target}' "$OUT/$mask.bed" -
    done
} > "$OUT/mask_summary.tsv"
awk '1' "$OUT/filter_counts.tsv" "$OUT/mask_summary.tsv"

if [[ $1 == --smoke ]]; then
    # One alignment must mask both c/d copies; also check the three-copy
    # repeat, the unrelated contig, and the serial call/mask summaries.
    awk '$1=="c" && $4=="d" || $1=="d" && $4=="c" {n++} END{exit n!=1}' "$OUT/segdup_pairs.tsv"
    for site in a:1999 a:8999 b:1999 c:1200 d:1200; do
        awk -v site="$site" 'BEGIN{split(site,s,":")} $1==s[1] && $2<=s[2] && s[2]<$3 {ok=1} END{exit !ok}' "$OUT/segdup.bed"
    done
    awk '$1=="unique" {bad=1} END{exit bad+0}' "$OUT/segdup.bed"
    awk 'END{exit !(NR==1 && $1=="unique" && $3==100 && $7=="both")}' "$OUT/post_segdup.bed"
    awk '$1=="flagger" || $1=="segdup" {n+=$2} $1=="combined_masks" {ok=($2==n && $3==n)} END{exit !ok}' "$OUT/mask_summary.tsv"
    echo 'Smoke test passed.'
fi
