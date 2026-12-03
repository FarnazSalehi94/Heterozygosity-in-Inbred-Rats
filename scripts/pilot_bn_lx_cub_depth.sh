#!/bin/bash
#SBATCH -J bn_depth
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=6
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_depth_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_depth_%j.e

# Measure autosomal depth in the original BAM after Flagger, SD, and repeat masks.
set -euo pipefail
module load samtools/1.16.1-gcc bedtools2/2.30.0 bcftools/1.19-gcc
export LC_ALL=C
if [[ $# -lt 1 || $# -gt 2 || ( $# == 2 && $2 != --smoke ) || ( $# == 1 && -z ${SLURM_JOB_ID:-} ) ]]; then
    echo "Use: sbatch $0 REPEATMASKER_DIR (or bash with --smoke appended)" >&2
    exit 1
fi
RM=$(realpath "$1")
SMOKE=${2:-}
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
STRAIN=${STRAIN:-BN_Lx_Cub}
DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
FA="$DIR/$STRAIN.pri.fa"
BAM="$DIR/$STRAIN.sorted.bam"
VCF="$RM/concordant_post_repeat.deepvariant.vcf.gz"
for file in "$FA" "$FA.fai" "$BAM" "$BAM.bai" "$RM/combined_masks.bed" "$RM/targets.bed" "$RM/post_repeat.tsv" "$VCF"; do
    [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_depth_${SLURM_JOB_ID:-smoke}.XXXXXX")
echo "Results: $OUT"
cd "$OUT"

if [[ $SMOKE == --smoke ]]; then
    # Include a known post-repeat candidate and nearby unmasked bases.
    read -r CONTIG POS < <(awk -F '\t' 'NR>1 && $6=="both"{print $2,$3; exit}' "$RM/post_repeat.tsv")
    START=$(( POS > 50000 ? POS-50000 : 0 ))
    END=$(awk -v c="$CONTIG" -v stop="$((POS+50000))" '$1==c{print ($2<stop?$2:stop)}' "$FA.fai")
    REGION="$CONTIG:$((START+1))-$END"
    printf '%s\t%s\t%s\n' "$CONTIG" "$START" "$END" > targets.bed
    awk -F '\t' -v c="$CONTIG" -v a="$START" -v b="$END" 'NR==1 || ($2==c && $3>a && $3<=b)' "$RM/post_repeat.tsv" > candidates.tsv
else
    ln -s "$RM/targets.bed" targets.bed
    ln -s "$RM/post_repeat.tsv" candidates.tsv
fi

# Remove non-ACGT sequence as well as the serial masks from the denominator.
python3 - "$FA" <<'PY' | sort -S 1G -k1,1 -k2,2n > non_acgt.bed
import re
import sys
pattern = re.compile(rb'[^ACGTacgt]+')
with open(sys.argv[1], 'rb') as fasta:
    for line in fasta:
        if line.startswith(b'>'):
            name = line[1:].split()[0].decode()
            offset = 0
        else:
            seq = line.rstrip(b'\r\n')
            for m in pattern.finditer(seq):
                print(name, offset + m.start(), offset + m.end(), sep='\t')
            offset += len(seq)
PY
sort -S 2G -m -k1,1 -k2,2n "$RM/combined_masks.bed" non_acgt.bed \
    | bedtools merge -i - > excluded.bed
bedtools subtract -sorted -a targets.bed -b excluded.bed > unmasked.bed
UNMASKED=$(awk '{n+=$3-$2} END{printf "%.0f",n}' unmasked.bed)
[[ $UNMASKED -gt 0 ]] || { echo 'No unmasked autosomal bases' >&2; exit 1; }

# Stream depths to a histogram and exact candidate depths, not a giant TSV.
# samtools -q is baseQ and -Q is MAPQ (opposite of bcftools mpileup).
# Deletions are not counted. Exclude supplementary reads in addition to defaults.
opts=()
if [[ $SMOKE == --smoke ]]; then opts=(-r "$REGION"); fi
: > site_depth.tsv
samtools depth -@ "$(( ${SLURM_CPUS_PER_TASK:-1}-1 ))" -b unmasked.bed -q 20 -Q 20 -G SUPPLEMENTARY "${opts[@]}" "$BAM" \
    | awk 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{if(NR>1) site[$2,$3]; next}
        {if ($3>0) hist[$3]++; if (($1,$2) in site) print $1,$2,$3 > "site_depth.tsv"}
        END{for(d in hist) printf "%d\t%.0f\n",d,hist[d]}' candidates.tsv - \
    | sort -k1,1n > nonzero_depth_hist.tsv
ZERO=$(awk -v n="$UNMASKED" '{n-=$2} END{printf "%.0f",n}' nonzero_depth_hist.tsv)
[[ $ZERO -ge 0 ]] || { echo 'Depth counts exceed unmasked span' >&2; exit 1; }
{ printf 'depth\tbases\n0\t%s\n' "$ZERO"; awk '1' nonzero_depth_hist.tsv; } > depth_hist.tsv

# Use the lower weighted median across unmasked autosomal bases, including zeros.
# Pilot limits are inclusive: ceil(0.5x median) through floor(1.75x median).
read -r MEDIAN LO HI < <(awk -v n="$UNMASKED" 'NR>1 {sum+=$2; if(2*sum>=n){m=$1; print m,int((m+1)/2),int(7*m/4); exit}}' depth_hist.tsv)
[[ $MEDIAN -gt 0 ]] || { echo 'Zero median depth; check inputs and masks' >&2; exit 1; }
awk -v m="$MEDIAN" -v lo="$LO" -v hi="$HI" -v u="$UNMASKED" 'BEGIN{OFS="\t"}
     NR>1{if ($1<lo) low+=$2; else if ($1>hi) high+=$2; else kept+=$2}
     END{print "unmasked_bp","median_depth","min_depth","max_depth","low_depth_bp","high_depth_bp","depth_callable_bp";
         printf "%.0f\t%d\t%d\t%d\t%.0f\t%.0f\t%.0f\n",u,m,lo,hi,low,high,kept}' depth_hist.tsv > depth_summary.tsv

# A missing depth row at an otherwise unmasked site means zero usable reads.
awk 'BEGIN{FS=OFS="\t"} NR>1 {print $2,$3-1,$3}' candidates.tsv | sort -k1,1 -k2,2n -u > candidate_sites.bed
bedtools intersect -v -sorted -a candidate_sites.bed -b unmasked.bed > outside_unmasked.bed
[[ ! -s outside_unmasked.bed ]] || { echo 'A post-repeat candidate is outside the unmasked target' >&2; exit 1; }
awk -v lo="$LO" -v hi="$HI" 'BEGIN{FS=OFS="\t"} FILENAME==ARGV[1]{dp[$1,$2]=$3; next}
    FNR==1{print $0,"bam_depth","depth_status"; next}
    {d=dp[$2,$3]+0; print $0,d,(d<lo ? "low" : (d>hi ? "high" : "pass"))}' \
    site_depth.tsv candidates.tsv > depth_candidates.tsv
awk -F '\t' 'NR==1 || $15=="pass"' depth_candidates.tsv > post_depth.tsv
awk 'BEGIN{FS=OFS="\t"; print "support","before","kept","low_depth","high_depth"}
    NR>1 {n[$6]++; c[$6,$15]++}
    END{split("both deepvariant_only bcftools_only",order," "); for(i=1;i<=3;i++){s=order[i]; print s,n[s]+0,c[s,"pass"]+0,c[s,"low"]+0,c[s,"high"]+0}}' \
    depth_candidates.tsv > depth_counts.tsv

awk 'BEGIN{FS=OFS="\t"} NR>1 && $6=="both" {print $2,$3-1,$3}' post_depth.tsv > concordant_post_depth.bed
awk 'BEGIN{FS=OFS="\t"} NR>1 && $6=="both" {print $2,$3,$4,$5}' post_depth.tsv | sort > concordant.keys.tsv
CAND=concordant_post_depth.deepvariant.vcf.gz
if [[ -s concordant_post_depth.bed ]]; then
    bcftools view -T concordant_post_depth.bed -Oz -o "$CAND" "$VCF"
else
    bcftools view -i '0' -Oz -o "$CAND" "$VCF"
fi
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$CAND" | sort | diff -u concordant.keys.tsv -
bcftools index "$CAND"
awk '1' depth_summary.tsv depth_counts.tsv
