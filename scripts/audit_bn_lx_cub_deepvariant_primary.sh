#!/bin/bash
# Audit DeepVariant as the primary caller without requiring bcftools support.
set -euo pipefail
module load samtools/1.16.1-gcc bedtools2/2.30.0 bcftools/1.19-gcc
export LC_ALL=C
[[ $# == 4 ]] || { echo "Use: $0 CALLER_DIR AB_DIR REPEAT_DIR DEPTH_DIR" >&2; exit 1; }
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
BAM="$PROJECT/deepvariant/assembly_to_reads/BN_Lx_Cub/BN_Lx_Cub.sorted.bam"
DV="$1/deepvariant.pass_het_snps.vcf.gz"
AB="$2/allele_balance.tsv"
MASK="$3/repeats.bed"
DEPTH="$4/depth_summary.tsv"
OUT=$(mktemp -d "$SCRATCH/BN_Lx_Cub_DV_primary.XXXXXX")
echo "Results: $OUT"
read -r LO HI < <(awk 'NR==2{print $3,$4}' "$DEPTH")

# Use the pre-allele-balance table to recover DeepVariant-pass candidates
# omitted by the original both-callers-pass rule.
awk 'BEGIN{FS=OFS="\t"} NR>1 && $9=="pass" {print $2,$3-1,$3,$4,$5,$6,$12}' "$AB" \
    | sort -k1,1 -k2,2n > "$OUT/post_dv_ab.bed"
bedtools intersect -sorted -v -a "$OUT/post_dv_ab.bed" -b "$MASK" > "$OUT/post_repeat.bed"
cut -f1-3 "$OUT/post_repeat.bed" | sort -u > "$OUT/sites.bed"
# Use the original depth pilot's BAM filters, querying only candidate sites.
samtools view -u -M -L "$OUT/sites.bed" "$BAM" \
    | samtools depth -b "$OUT/sites.bed" -q 20 -Q 20 -G SUPPLEMENTARY - > "$OUT/site_depth.tsv"
awk -v lo="$LO" -v hi="$HI" 'BEGIN{FS=OFS="\t"; print "strain","contig","pos1","ref","alt","raw_caller_support","bcftools_AB_status","bam_depth","depth_status"}
    FILENAME==ARGV[1]{depth[$1,$2]=$3; next}
    {dp=depth[$1,$3]+0; print "BN_Lx_Cub",$1,$3,$4,$5,$6,$7,dp,(dp<lo?"low":dp>hi?"high":"pass")}' \
    "$OUT/site_depth.tsv" "$OUT/post_repeat.bed" > "$OUT/deepvariant_depth.tsv"
awk -F '\t' 'NR==1 || $9=="pass"' "$OUT/deepvariant_depth.tsv" > "$OUT/deepvariant_candidates.tsv"
awk 'BEGIN{FS=OFS="\t"} NR>1{print $2,$3-1,$3}' "$OUT/deepvariant_candidates.tsv" > "$OUT/keep.bed"
awk 'BEGIN{FS=OFS="\t"} NR>1{print $2,$3,$4,$5}' "$OUT/deepvariant_candidates.tsv" | sort > "$OUT/keep.keys.tsv"
CAND="$OUT/BN_Lx_Cub.autosomal_deepvariant_candidates.vcf.gz"
if [[ -s "$OUT/keep.bed" ]]; then
    bcftools view -T "$OUT/keep.bed" -Oz -o "$CAND" "$DV"
else
    bcftools view -i '0' -Oz -o "$CAND" "$DV"
fi
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$CAND" | sort | diff -u "$OUT/keep.keys.tsv" -
bcftools index "$CAND"
awk 'BEGIN{FS=OFS="\t"; print "raw_caller_support","bcftools_AB_status","before_depth","depth_pass","depth_low","depth_high"}
    NR>1 {n[$6,$7]++; d[$6,$7,$9]++}
    END {print "both","pass",n["both","pass"]+0,d["both","pass","pass"]+0,d["both","pass","low"]+0,d["both","pass","high"]+0;
         print "both","skewed",n["both","skewed"]+0,d["both","skewed","pass"]+0,d["both","skewed","low"]+0,d["both","skewed","high"]+0;
         print "deepvariant_only","not_called",n["deepvariant_only","not_called"]+0,d["deepvariant_only","not_called","pass"]+0,d["deepvariant_only","not_called","low"]+0,d["deepvariant_only","not_called","high"]+0}' \
    "$OUT/deepvariant_depth.tsv" > "$OUT/summary.tsv"
awk '1' "$OUT/summary.tsv"
