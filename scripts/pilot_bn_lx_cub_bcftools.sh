#!/bin/bash
#SBATCH -J bn_bcftools
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_bcftools_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_bcftools_%j.e

# Call one male strain's autosomal SNPs with bcftools and compare with DeepVariant.
set -euo pipefail
module load bcftools/1.19-gcc samtools/1.16.1-gcc
export LC_ALL=C

if [[ ${1:-} == --smoke && $# == 1 ]]; then
    SMOKE=1
    SHARDS=1
elif [[ $# == 0 && -n ${SLURM_JOB_ID:-} ]]; then
    SMOKE=0
    SHARDS=${SLURM_CPUS_PER_TASK:-8}
else
    echo "Submit with sbatch, or use --smoke for a small local test." >&2
    exit 1
fi

STRAIN=${STRAIN:-BN_Lx_Cub}
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
RATTY=${RATTY:-/lustre/isaac24/proj/UTHSC0013/guarracino/ratty}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
FA="$DIR/$STRAIN.pri.fa"
BAM="$DIR/$STRAIN.sorted.bam"
DV="$DIR/$STRAIN.deepvar.vcf.gz"
if [[ ! -s "$DV" ]]; then DV="$DIR/$STRAIN.deepvar.vcf"; fi
PARTITIONS="$RATTY/partitions/$STRAIN.pri.partitions.tsv"
MAPPING="$RATTY/partitions/$STRAIN.pri.mapping.paf"
for file in "$FA" "$FA.fai" "$BAM" "$BAM.bai" "$DV" "$PARTITIONS" "$MAPPING"; do
    [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done
samtools quickcheck "$BAM"
samtools view -H "$BAM" | awk -F '\t' '/^@SQ/ {sn=ln=""; for(i=2;i<=NF;i++) {
    if($i~/^SN:/) sn=substr($i,4); if($i~/^LN:/) ln=substr($i,4)
} print sn "\t" ln}' | diff -u <(cut -f1,2 "$FA.fai") -
[[ $(bcftools query -l "$DV" | wc -l) -eq 1 ]] || { echo 'Expected a single DeepVariant sample' >&2; exit 1; }
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_bcftools_${SLURM_JOB_ID:-smoke}.XXXXXX")
echo "Results: $OUT"

# Retain autosome-assigned contigs unless they also have an X/Y partition hit.
# Use FAI order so the shard VCFs can be concatenated without re-sorting variants.
awk '$6 ~ /#chr[XY]($|_)/ {print $1}' "$MAPPING" | sort -u > "$OUT/sex_hits.txt"
awk 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{sex[$1]; next}
    FILENAME==ARGV[2]{if ($2 ~ /^chr([1-9]|1[0-9]|20)$/ && !($1 in sex)) auto[$1]; next}
    $1 in auto {print $1,0,$2}' "$OUT/sex_hits.txt" "$PARTITIONS" "$FA.fai" > "$OUT/autosomes.bed"
[[ -s "$OUT/autosomes.bed" ]] || { echo 'No autosomal regions selected' >&2; exit 1; }
if (( SMOKE )); then
    awk 'BEGIN{OFS="\t"} NR==1 {print $1,0,($3<250000?$3:250000)}' "$OUT/autosomes.bed" > "$OUT/smoke.bed"
    REGIONS="$OUT/smoke.bed"
else
    REGIONS="$OUT/autosomes.bed"
fi
read -r N_CONTIGS N_BP < <(awk '{bp+=$3-$2} END{print NR,bp}' "$REGIONS")
printf 'Calling %s contigs (%s bp) across up to %s shards\n' "$N_CONTIGS" "$N_BP" "$SHARDS"

# Balance whole-contig shards by cumulative assembly length; no contig is split.
awk -v out="$OUT" -v target="$(( (N_BP+SHARDS-1)/SHARDS ))" \
    '{print > (out "/shard." sprintf("%03d", int(bp/target)) ".bed"); bp+=$3-$2}' "$REGIONS"

HET='GT="het" && REF~"^[ACGT]$" && ALT~"^[ACGT]$"'
call_shard() {
    local bed=$1 stem=${1%.bed}
    echo "Calling ${bed##*/}"
    # Use HiFi quality settings, no BAQ, MAPQ/baseQ >=20 and SNP-only likelihoods.
    # The 250-read pileup cap is not a collapsed-repeat depth filter.
    bcftools mpileup -X pacbio-ccs -B -I -q 20 -Q 20 -d 250 --ignore-RG \
        -a FORMAT/AD,FORMAT/DP -R "$bed" -f "$FA" -Ou "$BAM" \
    | bcftools call -m -v --ploidy 2 -a GQ -Ou \
    | bcftools filter -s LowQual -e 'QUAL="." || QUAL<20 || FMT/GQ="." || FMT/GQ<20' -Ou \
    | bcftools view -f PASS -m2 -M2 -v snps -i "$HET" -Oz -o "$stem.vcf.gz"
}
export -f call_shard
export FA BAM HET
beds=("$OUT"/shard.*.bed)
printf '%s\0' "${beds[@]}" | xargs -0 -n 1 -P "$SHARDS" bash -o pipefail -c \
    'call_shard "$1" 2> "${1%.bed}.log"' _
vcfs=("${beds[@]/%.bed/.vcf.gz}")
bcftools concat -Oz -o "$OUT/bcftools.pass_het_snps.vcf.gz" "${vcfs[@]}"
bcftools view -T "$REGIONS" -f PASS -m2 -M2 -v snps -i "$HET" -Oz \
    -o "$OUT/deepvariant.pass_het_snps.vcf.gz" "$DV"

for caller in deepvariant bcftools; do
    vcf="$OUT/$caller.pass_het_snps.vcf.gz"
    bcftools index "$vcf"
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$vcf" | sort -u > "$OUT/$caller.keys.tsv"
done

# Match alleles, not merely positions. Compare unique records, not VCF row counts.
awk 'FILENAME==ARGV[1]{a[$0]; next} {if ($0 in a) {print $0 "\tboth"; delete a[$0]}
    else print $0 "\tbcftools_only"} END{for (key in a) print key "\tdeepvariant_only"}' \
    "$OUT/deepvariant.keys.tsv" "$OUT/bcftools.keys.tsv" \
    | sort -k1,1V -k2,2n -k3,3 -k4,4 > "$OUT/support.body.tsv"
{
    printf 'strain\tcontig\tpos1\tref\talt\tsupport\n'
    awk -v strain="$STRAIN" '{print strain "\t" $0}' "$OUT/support.body.tsv"
} > "$OUT/caller_support.tsv"
awk -v s="$STRAIN" -v c="$N_CONTIGS" -v bp="$N_BP" 'BEGIN{FS=OFS="\t"}
    {n[$5]++} END{both=n["both"]+0; dv=n["deepvariant_only"]+0; bc=n["bcftools_only"]+0;
    print "strain","target_contigs","target_bp","deepvariant_pass_het_snps","bcftools_pass_het_snps","both","deepvariant_only","bcftools_only";
    print s,c,bp,dv+both,bc+both,both,dv,bc}' "$OUT/support.body.tsv" > "$OUT/summary.tsv"
awk '1' "$OUT/summary.tsv"
