#!/bin/bash
#SBATCH -J bn_repeatmasker
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=48
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_repeatmasker_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_repeatmasker_%j.e

# Annotate the primary assembly and exclude all reported repeat intervals.
set -euo pipefail
module load bedtools2/2.30.0 samtools/1.16.1-gcc bcftools/1.19-gcc gcc-runtime/13.4.0
export LC_ALL=C

if [[ $# -lt 2 || $# -gt 3 || ( $# == 3 && $3 != --smoke ) || ( $# == 2 && -z ${SLURM_JOB_ID:-} ) ]]; then
    echo "Use: sbatch $0 ALLELE_BALANCE_DIR SEGDUP_DIR (or bash with --smoke appended)" >&2
    exit 1
fi
AB=$(realpath "$1")
SD=$(realpath "$2")
SMOKE=${3:-}
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
TOOLS="$PROJECT/tools"
RM="$TOOLS/RepeatMasker"
# The standalone RMBlast build requires newer glibc than ISAAC has.
RMBLAST="$TOOLS/conda/bin"
TRF="$TOOLS/trf"
STRAIN=${STRAIN:-BN_Lx_Cub}
SOURCE="$PROJECT/deepvariant/assembly_to_reads/$STRAIN/$STRAIN.pri.fa"
INPUT_VCF="$AB/concordant_post_ab.deepvariant.vcf.gz"
for file in "$SOURCE" "$SOURCE.fai" "$AB/post_ab.tsv" "$INPUT_VCF" "$SD/targets.sorted.bed" "$SD/combined_masks.bed" "$RM/Libraries/RepeatMaskerLib.h5"; do
    [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done

OUT=$(mktemp -d "$SCRATCH/${STRAIN}_RepeatMasker_${SLURM_JOB_ID:-smoke}.XXXXXX")
echo "Results: $OUT"
cd "$OUT"
# Use a private writable library cache; link only the database and support files.
mkdir libraries
for file in "$RM/Libraries/"*; do
    [[ -f "$file" ]] && ln -s "$file" "libraries/${file##*/}"
done
export PATH="$RMBLAST:$PATH"
"$RMBLAST/python3" "$RM/famdb.py" -i libraries/RepeatMaskerLib.h5 info > library_info.txt
"$RMBLAST/rmblastn" -version > rmblast_version.txt

if [[ $SMOKE == --smoke ]]; then
    # Keep coordinates unchanged by extracting a prefix of an autosomal contig.
    if [[ $STRAIN == BN_Lx_Cub ]]; then
        CONTIG=ptg000096l
        END=250000
    else
        read -r CONTIG END < <(awk '$3>=250000 {print $1,250000; exit}' "$SD/targets.sorted.bed")
    fi
    samtools faidx "$SOURCE" "$CONTIG:1-$END" | awk -v c="$CONTIG" 'NR==1 {print ">" c; next} {print}' > query.fa
    samtools faidx query.fa
    printf '%s\t0\t%s\n' "$CONTIG" "$END" > targets.bed
    awk -F '\t' -v c="$CONTIG" -v e="$END" 'NR==1 || ($2==c && $3<=e)' "$AB/post_ab.tsv" > candidates.tsv
    PA=1
else
    ln -s "$SOURCE" query.fa
    ln -s "$SOURCE.fai" query.fa.fai
    ln -s "$SD/targets.sorted.bed" targets.bed
    ln -s "$AB/post_ab.tsv" candidates.tsv
    PA=$(( SLURM_CPUS_PER_TASK / 4 )) # RMBlast uses four threads per worker.
fi

# Default sensitivity, rat species library, including simple/low-complexity repeats.
"$RM/RepeatMasker" -engine rmblast -rmblast_dir "$RMBLAST" -trf_prgm "$TRF" \
    -libdir "$OUT/libraries" -species 'Rattus norvegicus' -pa "$PA" -xsmall -dir "$OUT" query.fa \
    > repeatmasker.log 2>&1
if [[ ! -s query.fa.out || ! -s query.fa.tbl ]] || ! grep -qx 'done[[:space:]]*' repeatmasker.log; then
    echo 'RepeatMasker did not finish writing annotations; see repeatmasker.log' >&2
    exit 1
fi

sort_bed() { sort -S 4G -T "$OUT" -k1,1 -k2,2n -k3,3n "$@"; }
# .out query coordinates are 1-based inclusive. BED is 0-based half-open.
awk 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{len[$1]=$2; next}
    $1~/^[0-9]+$/ {
        if (!($5 in len) || $6!~/^[0-9]+$/ || $7!~/^[0-9]+$/ || $6<1 || $6>$7 || $7>len[$5]) {
            print "Invalid RepeatMasker query interval: " $0 > "/dev/stderr"; bad=1; exit
        }
        print $5,$6-1,$7; ++n
    } END{exit (bad || !n)}' query.fa.fai query.fa.out \
    | sort_bed | bedtools merge -i - > repeats.bed

# Keep the AD/support columns on surviving calls, and make a candidate VCF.
awk 'BEGIN{FS=OFS="\t"} NR>1 {print $2,$3-1,$3,$6,$0}' candidates.tsv | sort_bed > pre_repeat.bed
bedtools intersect -v -sorted -a pre_repeat.bed -b repeats.bed > post_repeat.bed
{ head -n1 candidates.tsv; cut -f5- post_repeat.bed; } > post_repeat.tsv
awk 'BEGIN{OFS="\t"; print "support","before","kept","removed"}
    FILENAME==ARGV[1]{n[$4]++; next} {k[$4]++}
    END{split("both deepvariant_only bcftools_only",order," "); for(i=1;i<=3;i++){s=order[i]; print s,n[s]+0,k[s]+0,n[s]-k[s]}}' \
    pre_repeat.bed post_repeat.bed > repeat_counts.tsv

awk 'BEGIN{OFS="\t"} $4=="both" {print $1,$2,$3}' post_repeat.bed > concordant_post_repeat.bed
awk 'BEGIN{FS=OFS="\t"} NR>1 && $6=="both" {print $2,$3,$4,$5}' post_repeat.tsv | sort > concordant.keys.tsv
CAND=concordant_post_repeat.deepvariant.vcf.gz
if [[ -s concordant_post_repeat.bed ]]; then
    bcftools view -T concordant_post_repeat.bed -Oz -o "$CAND" "$INPUT_VCF"
else
    bcftools view -i '0' -Oz -o "$CAND" "$INPUT_VCF"
fi
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "$CAND" | sort | diff -u concordant.keys.tsv -
bcftools index "$CAND"

# Report excluded span; remaining unmasked bases are not yet depth-callable.
if [[ $SMOKE == --smoke ]]; then
    bedtools intersect -sorted -a "$SD/combined_masks.bed" -b targets.bed > previous_masks.bed
else
    ln -s "$SD/combined_masks.bed" previous_masks.bed
fi
sort_bed previous_masks.bed repeats.bed | bedtools merge -i - > combined_masks.bed
{
    printf 'mask\tassembly_or_smoke_window_bp\tautosomal_target_bp\n'
    for mask in repeats previous_masks combined_masks; do
        bedtools intersect -wo -sorted -a "$mask.bed" -b targets.bed \
            | awk -v m="$mask" 'FILENAME==ARGV[1]{all+=$3-$2; next} {target+=$NF}
                END{printf "%s\t%.0f\t%.0f\n",m,all,target}' "$mask.bed" -
    done
} > mask_summary.tsv
awk '1' repeat_counts.tsv mask_summary.tsv
