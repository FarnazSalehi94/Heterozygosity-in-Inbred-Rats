#!/bin/bash
# Report both callers independently after filtering, and their exact overlap.
set -euo pipefail
module load samtools/1.16.1-gcc bedtools2/2.30.0 bcftools/1.19-gcc
export LC_ALL=C
[[ $# == 5 ]] || { echo "Use: $0 CALLER_DIR SEGDUP_DIR AB_DIR REPEAT_DIR DEPTH_DIR" >&2; exit 1; }
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
STRAIN=${STRAIN:-BN_Lx_Cub}
BAM="$PROJECT/deepvariant/assembly_to_reads/$STRAIN/$STRAIN.sorted.bam"
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_caller_sets.XXXXXX")
echo "Results: $OUT"
read -r LO HI < <(awk 'NR==2{print $3,$4}' "$5/depth_summary.tsv")

# Keep a site for each caller whose own allele balance passes. Columns 8/9
# are the corresponding DeepVariant/bcftools pass flags; 7 is raw support.
awk 'BEGIN{FS=OFS="\t"} NR>1 && ($9=="pass" || $12=="pass") {
    print $2,$3-1,$3,$4,$5,$1,$6,($9=="pass"),($12=="pass")}' "$3/allele_balance.tsv" \
    | sort -k1,1 -k2,2n > "$OUT/post_ab.bed"
bedtools intersect -sorted -v -a "$OUT/post_ab.bed" -b "$4/repeats.bed" > "$OUT/post_repeat.bed"
cut -f1-3 "$OUT/post_repeat.bed" | sort -u > "$OUT/sites.bed"
: > "$OUT/site_depth.tsv"
if [[ -s "$OUT/sites.bed" ]]; then
    samtools view -u -M -L "$OUT/sites.bed" "$BAM" \
        | samtools depth -b "$OUT/sites.bed" -q 20 -Q 20 -G SUPPLEMENTARY - > "$OUT/site_depth.tsv"
fi
awk -v lo="$LO" -v hi="$HI" 'BEGIN{FS=OFS="\t"} FILENAME==ARGV[1]{d[$1,$2]=$3; next}
    {dp=d[$1,$3]+0; if(dp>=lo && dp<=hi) print $0,dp}' "$OUT/site_depth.tsv" "$OUT/post_repeat.bed" \
    > "$OUT/post_depth.bed"

# At each stage the 'only' columns mean the other caller did not pass
# through that stage; they do not necessarily mean it never called the site.
cp "$2/filter_counts.tsv" "$OUT/caller_waterfall.tsv"
for stage in post_ab post_repeat post_depth; do
    awk -v stage="$stage" 'BEGIN{OFS="\t"} {dv+=$8; bc+=$9; both+=($8 && $9)}
        END{print stage,dv+0,bc+0,both+0,dv-both,bc-both}' "$OUT/$stage.bed" >> "$OUT/caller_waterfall.tsv"
done

for set in deepvariant bcftools concordant; do
    if [[ $set == bcftools ]]; then source="$1/bcftools.pass_het_snps.vcf.gz"; else source="$1/deepvariant.pass_het_snps.vcf.gz"; fi
    awk -v set="$set" 'BEGIN{FS=OFS="\t"; print "contig","pos1","ref","alt","bam_depth","callers","raw_support"}
        (set=="deepvariant" && $8) || (set=="bcftools" && $9) || (set=="concordant" && $8 && $9) {
            callers=$8 ? ($9 ? "DeepVariant,bcftools" : "DeepVariant") : "bcftools"
            print $1,$3,$4,$5,$10,callers,$7}' "$OUT/post_depth.bed" > "$OUT/$set.depth.tsv"
    awk 'BEGIN{OFS="\t"} NR>1{print $1,$2-1,$2}' "$OUT/$set.depth.tsv" > "$OUT/$set.bed"
    awk 'BEGIN{OFS="\t"} NR>1{print $1,$2,$3,$4}' "$OUT/$set.depth.tsv" | sort > "$OUT/$set.keys.tsv"
    vcf="$OUT/$set.vcf.gz"
    if [[ -s "$OUT/$set.bed" ]]; then
        bcftools view -T "$OUT/$set.bed" -Oz -o "$vcf" "$source"
    else
        bcftools view -i '0' -Oz -o "$vcf" "$source"
    fi
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$vcf" | sort | diff -u "$OUT/$set.keys.tsv" -
    bcftools index "$vcf"
done
awk '1' "$OUT/caller_waterfall.tsv"
