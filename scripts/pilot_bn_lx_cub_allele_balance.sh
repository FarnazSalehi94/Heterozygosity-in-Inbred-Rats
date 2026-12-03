#!/bin/bash
#SBATCH -J bn_ab
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_ab_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_ab_%j.e

# Apply the existing 0.25–0.75 rule using FORMAT/AD and exact allele keys.
set -euo pipefail
module load bcftools/1.19-gcc
export LC_ALL=C

if [[ $# != 2 ]]; then
    echo "Use: $0 CALLER_PILOT_DIR SEGDUP_PILOT_DIR" >&2
    exit 1
fi
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
DV="$1/deepvariant.pass_het_snps.vcf.gz"
BC="$1/bcftools.pass_het_snps.vcf.gz"
POST_SD="$2/post_segdup.bed"
for file in "$DV" "$BC" "$POST_SD"; do
    [[ -f "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done
STRAIN=${STRAIN:-BN_Lx_Cub}
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_AB_${SLURM_JOB_ID:-local}.XXXXXX")
echo "Results: $OUT"

for caller in deepvariant bcftools; do
    if [[ $caller == deepvariant ]]; then vcf=$DV; else vcf=$BC; fi
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n' "$vcf" > "$OUT/$caller.ad.tsv"
done

# Annotate every post-segdup candidate. Concordant calls must pass in both
# callers; single-caller calls are kept separately if that caller passes.
awk 'BEGIN{FS=OFS="\t"; print "strain","contig","pos1","ref","alt","support","deepvariant_AD","deepvariant_AB","deepvariant_AB_status","bcftools_AD","bcftools_AB","bcftools_AB_status","keep"}
    function balance(ad, a,n,total) {
        n=split(ad,a,","); total=a[1]+a[2]
        if (n!=2 || a[1]!~/^[0-9]+$/ || a[2]!~/^[0-9]+$/ || total==0) return ".\tmissing"
        return sprintf("%.6f",a[2]/total) "\t" (4*a[2]>=total && 4*a[2]<=3*total ? "pass" : "skewed")
    }
    FILENAME==ARGV[1] || FILENAME==ARGV[2] {
        k=$1 FS $2 FS $3 FS $4
        if (FILENAME==ARGV[1]) {if (k in dv) bad=1; dv[k]=$5}
        else {if (k in bc) bad=1; bc[k]=$5}
        next
    }
    {
        k=$1 FS $3 FS $5 FS $6
        support=(k in dv) ? ((k in bc) ? "both" : "deepvariant_only") : ((k in bc) ? "bcftools_only" : "none")
        if ($2!=$3-1 || $7!=support || support=="none" || k in seen) {print "Unexpected candidate: " $0 > "/dev/stderr"; bad=1; next}
        seen[k]=1
        da=(k in dv) ? dv[k] : "."; ba=(k in bc) ? bc[k] : "."
        ds=(k in dv) ? balance(da) : ".\tnot_called"
        bs=(k in bc) ? balance(ba) : ".\tnot_called"
        keep=(ds ~ /\t(pass|not_called)$/ && bs ~ /\t(pass|not_called)$/)
        print $4,$1,$3,$5,$6,support,da,ds,ba,bs,(keep ? "yes" : "no")
    }
    END{exit bad+0}' "$OUT/deepvariant.ad.tsv" "$OUT/bcftools.ad.tsv" "$POST_SD" > "$OUT/allele_balance.tsv"
awk -F'\t' 'NR==1 || $13=="yes"' "$OUT/allele_balance.tsv" > "$OUT/post_ab.tsv"
awk -F'\t' 'BEGIN{OFS=FS; print "support","before","kept","removed","missing_AD_in_called_caller"}
    NR>1 {n[$6]++; kept[$6]+=($13=="yes"); missing[$6]+=($9=="missing" || $12=="missing")}
    END{split("both deepvariant_only bcftools_only",order," "); for (i=1;i<=3;i++) {
        k=order[i]; print k,n[k]+0,kept[k]+0,n[k]-kept[k],missing[k]+0}}' "$OUT/allele_balance.tsv" > "$OUT/ab_counts.tsv"

# Write a DeepVariant VCF for concordant survivors. Check the exact allele
# keys after BED subsetting so a same-position different allele cannot slip in.
awk 'BEGIN{FS=OFS="\t"} NR>1 && $6=="both" {print $2,$3-1,$3}' "$OUT/post_ab.tsv" > "$OUT/concordant_post_ab.bed"
awk 'BEGIN{FS=OFS="\t"} NR>1 && $6=="both" {print $2,$3,$4,$5}' "$OUT/post_ab.tsv" | sort > "$OUT/concordant.keys.tsv"
CAND="$OUT/concordant_post_ab.deepvariant.vcf.gz"
if [[ -s "$OUT/concordant_post_ab.bed" ]]; then
    bcftools view -T "$OUT/concordant_post_ab.bed" -Oz -o "$CAND" "$DV"
else
    bcftools view -i '0' -Oz -o "$CAND" "$DV"
fi
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$CAND" | sort | diff -u "$OUT/concordant.keys.tsv" -
bcftools index "$CAND"
awk '1' "$OUT/ab_counts.tsv"
