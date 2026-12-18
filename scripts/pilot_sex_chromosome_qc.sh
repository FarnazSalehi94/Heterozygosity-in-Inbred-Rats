#!/bin/bash
#SBATCH -J rat_sex_qc
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=02:00:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/sex_qc_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/sex_qc_%j.e

# Restricted male X/Y negative control; does not define or mask PAR.
set -euo pipefail
module load samtools/1.16.1-gcc bcftools/1.19-gcc bedtools2/2.30.0
export LC_ALL=C
[[ $# == 2 ]] || { echo "Use: sbatch $0 STRAIN REPO_DIR" >&2; exit 1; }
STRAIN=$1
REPO=$(realpath "$2")
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
RATTY=${RATTY:-/lustre/isaac24/proj/UTHSC0013/guarracino/ratty}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
BAM="$DIR/$STRAIN.sorted.bam"
VCF="$DIR/$STRAIN.deepvar.vcf"
FAI="$DIR/$STRAIN.pri.fa.fai"
REF_FAI="$PROJECT/GRCr8.fa.fai"
CHAIN="$PROJECT/deepvariant/segdup_removal/minimap2/$STRAIN.asm_to_ref.chain"
PARTITIONS="$RATTY/partitions/$STRAIN.pri.partitions.tsv"
case "$STRAIN" in
    BN_Lx_Cub)
        SD="$SCRATCH/BN_Lx_Cub_segdup_6706744.DtegYY"
        RM="$SCRATCH/BN_Lx_Cub_RepeatMasker_6713384.QA6Ivb"
        DEPTH="$SCRATCH/BN_Lx_Cub_depth_6721109.lh4QLS"
        ;;
    BXH6_CubMcwi)
        RUN="$SCRATCH/BXH6_CubMcwi_autosomal.JBJAAH"
        read -r SD < "$RUN/segdup.path"
        read -r RM < "$RUN/repeat.path"
        read -r DEPTH < "$RUN/depth.path"
        ;;
    *) echo "Unconfigured pilot strain: $STRAIN" >&2; exit 1 ;;
esac
for f in "$BAM" "$BAM.bai" "$VCF" "$FAI" "$REF_FAI" "$CHAIN" "$PARTITIONS" "$SD/flagger.bed" "$SD/segdup.bed" "$RM/repeats.bed"; do
    [[ -s $f ]] || { echo "Missing input: $f" >&2; exit 1; }
done
[[ -f "$DEPTH/non_acgt.bed" ]]
samtools quickcheck "$BAM"
[[ $(bcftools query -l "$VCF" | wc -l) -eq 1 ]]
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_sex_qc_${SLURM_JOB_ID:-local}.XXXXXX")
echo "Results: $OUT"
cd "$OUT"
sort_bed() { sort -S 1G -T "$OUT" -k1,1 -k2,2n -k3,3n "$@"; }
awk 'FILENAME==ARGV[1]{asm[$1]=$2;next} FILENAME==ARGV[2]{ref[$1]=$2;next}
    $1=="chain" && (!($3 in asm)||$4!=asm[$3]||$5!="+"||!($8 in ref)||$9!=ref[$8]){print "Chain mismatch: " $0 > "/dev/stderr";exit 1}' \
    "$FAI" "$REF_FAI" "$CHAIN"
# Reuse the same exclusion masks for the control denominators.
sort_bed "$RM/combined_masks.bed" "$DEPTH/non_acgt.bed" | bedtools merge -i - > excluded.bed
printf 'strain\tcontrol\ttarget_bp\tpass_het_snps\tpost_flagger\tpost_segdup\tpost_ab\tpost_repeat\tunmasked_acgt_bp\tmedian_depth\tmin_depth\tmax_depth\tdepth_callable_bp\tpost_depth\thets_per_callable_mb\tdiploid_vcf_records_before_filters\n' > summary.tsv

for chr in chrX chrY; do
    mkdir "$chr"
    cd "$chr"
    # Interior only: exclude 5 Mb on both ends of the GRCr8 sex chromosomes.
    # A guard band, not a statement of the rat PAR coordinates.
    awk -v c="grcr8#1#$chr" 'BEGIN{OFS="\t"} $1==c && $2>10000000 {print $1,5000000,$2-5000000}' "$REF_FAI" > reference_window.bed
    [[ -s reference_window.bed ]]
    python3 "$REPO/scripts/project_reference_windows.py" reference_window.bed "$CHAIN" \
        | awk -v c="$chr" 'FILENAME==ARGV[1]{if($2==c) matched[$1];next} $1 in matched' "$PARTITIONS" - \
        | sort_bed | bedtools merge -i - > projected.bed
    # Remove target spans also aligned to a different chromosome/sequence.
    # Same-sex unlocalized scaffolds are allowed for this conflict screen only.
    awk -v c="grcr8#1#$chr" 'BEGIN{OFS="\t"} $1=="chain" && $8!=c && index($8,c "_unlocalized_")!=1 {print $3,$6,$7}' "$CHAIN" \
        | sort_bed | bedtools merge -i - > conflicts.bed
    bedtools subtract -sorted -a projected.bed -b conflicts.bed > target.bed
    TARGET_BP=$(awk '{n+=$3-$2} END{printf "%.0f",n}' target.bed)
    [[ $TARGET_BP -gt 0 ]] || { echo "Empty control: $STRAIN $chr" >&2; exit 1; }

    # Use the existing diploid DeepVariant calls; do not force haploid GTs.
    # Check actual diploid genotype records in this target before counting hets.
    DIPLOID=$(bcftools view -T target.bed -Ou "$VCF" | bcftools query -f '[%GT]\n' | awk '/^[0-9]+[\/|][0-9]+$/{n++}END{print n+0}')
    [[ $DIPLOID -gt 0 ]] || { echo "No diploid genotype records: $STRAIN $chr" >&2; exit 1; }
    bcftools view -T target.bed -f PASS -m2 -M2 -v snps -i 'GT="het" && REF~"^[ACGT]$" && ALT~"^[ACGT]$"' -Ou "$VCF" \
        | bcftools query -f '%CHROM\t%POS0\t%POS\t%REF\t%ALT\t[%AD]\n' | sort_bed > pass_het.bed
    bedtools intersect -sorted -v -a pass_het.bed -b "$SD/flagger.bed" > post_flagger.bed
    bedtools intersect -sorted -v -a post_flagger.bed -b "$SD/segdup.bed" > post_segdup.bed
    awk 'split($6,a,",")==2 && a[1]~/^[0-9]+$/ && a[2]~/^[0-9]+$/ {t=a[1]+a[2]; if(t>0&&4*a[2]>=t&&4*a[2]<=3*t) print}' post_segdup.bed > post_ab.bed
    bedtools intersect -sorted -v -a post_ab.bed -b "$RM/repeats.bed" > post_repeat.bed

    bedtools subtract -sorted -a target.bed -b ../excluded.bed > unmasked.bed
    UNMASKED=$(awk '{n+=$3-$2}END{printf "%.0f",n}' unmasked.bed)
    [[ $UNMASKED -gt 0 ]]
    bedtools intersect -sorted -v -a post_repeat.bed -b unmasked.bed > outside_unmasked.bed
    [[ ! -s outside_unmasked.bed ]] || { echo "A candidate is outside the unmasked target: $STRAIN $chr" >&2; exit 1; }
    : > site_depth.tsv
    samtools view -u -M -L unmasked.bed "$BAM" \
        | samtools depth -b unmasked.bed -q 20 -Q 20 -G SUPPLEMENTARY - \
        | awk 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{site[$1,$3];next}
            {if($3>0)h[$3]++;if(($1,$2) in site) print $1,$2,$3 > "site_depth.tsv"}
            END{for(k in h) print k,h[k]}' post_repeat.bed - | sort -k1,1n > nonzero_depth_hist.tsv
    ZERO=$(awk -v n="$UNMASKED" '{n-=$2}END{printf "%.0f",n}' nonzero_depth_hist.tsv)
    [[ $ZERO -ge 0 ]]
    { printf 'depth\tbases\n0\t%s\n' "$ZERO"; awk '1' nonzero_depth_hist.tsv; } > depth_hist.tsv
    read -r MED LOW HIGH < <(awk -v n="$UNMASKED" 'NR>1{sum+=$2;if(2*sum>=n){m=$1;print m,int((m+1)/2),int(7*m/4);exit}}' depth_hist.tsv)
    [[ $MED -gt 0 ]] || { echo "Zero median diagnostic depth: $STRAIN $chr" >&2; exit 1; }
    CALLABLE=$(awk -v lo="$LOW" -v hi="$HIGH" 'NR>1&&$1>=lo&&$1<=hi{n+=$2}END{printf "%.0f",n}' depth_hist.tsv)
    [[ $CALLABLE -gt 0 ]]
    awk -v lo="$LOW" -v hi="$HIGH" 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{d[$1,$2]=$3;next}
        {dp=d[$1,$3]+0;if(dp>=lo&&dp<=hi)print $0,dp}' site_depth.tsv post_repeat.bed > post_depth.bed
    N=$(wc -l < post_depth.bed)
    RATE=$(awk -v n="$N" -v bp="$CALLABLE" 'BEGIN{printf "%.6f",1e6*n/bp}')
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "$STRAIN" "$chr" "$TARGET_BP" "$(wc -l < pass_het.bed)" "$(wc -l < post_flagger.bed)" \
        "$(wc -l < post_segdup.bed)" "$(wc -l < post_ab.bed)" "$(wc -l < post_repeat.bed)" \
        "$UNMASKED" "$MED" "$LOW" "$HIGH" "$CALLABLE" "$N" "$RATE" "$DIPLOID" >> "$OUT/summary.tsv"
    cd "$OUT"
done
awk '1' summary.tsv
