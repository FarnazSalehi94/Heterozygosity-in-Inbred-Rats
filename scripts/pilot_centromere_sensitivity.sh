#!/bin/bash
#SBATCH -J rat_satellite
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=12
#SBATCH --mem=40G
#SBATCH --time=06:00:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/centromere_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/centromere_%j.e

# Sensitivity analysis only: leave cohort VCFs and masks unchanged.
set -euo pipefail
module load samtools/1.16.1-gcc bedtools2/2.30.0
export LC_ALL=C
[[ $# == 2 ]] || { echo "Use: sbatch $0 STRAIN REPO_DIR" >&2; exit 1; }
STRAIN=$1
REPO=$(realpath "$2")
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
TOOLS="$PROJECT/tools"
THREADS=${SLURM_CPUS_PER_TASK:-2}
DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
FA="$DIR/$STRAIN.pri.fa"
BAM="$DIR/$STRAIN.sorted.bam"
CHAIN="$PROJECT/deepvariant/segdup_removal/minimap2/$STRAIN.asm_to_ref.chain"
case "$STRAIN" in
    BN_Lx_Cub) DEPTH="$SCRATCH/BN_Lx_Cub_depth_6721109.lh4QLS" ;;
    BXH6_CubMcwi) read -r DEPTH < "$SCRATCH/BXH6_CubMcwi_autosomal.JBJAAH/depth.path" ;;
    FXLE12_StmMcwi) read -r DEPTH < "$SCRATCH/rat_autosomal_cohort.yrdHav/$STRAIN/depth.path" ;;
    *) echo "No baseline depth run configured for $STRAIN" >&2; exit 1 ;;
esac
for f in "$FA" "$FA.fai" "$BAM" "$BAM.bai" "$CHAIN" "$DEPTH/unmasked.bed" "$DEPTH/depth_summary.tsv"; do
    [[ -s $f ]] || { echo "Missing input: $f" >&2; exit 1; }
done
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_centromere_${SLURM_JOB_ID:-local}.XXXXXX")
echo "Results: $OUT"
cd "$OUT"
mkdir kmc_tmp
sort_bed() { sort -S 2G -T "$OUT" -k1,1 -k2,2n -k3,3n "$@"; }

# Discovery is assembly-specific. Use the SRF authors' k-mer settings for assemblies.
"$TOOLS/bin/kmc" -fm -k151 -ci20 -cs100000 -m20 -t"$THREADS" "$FA" k151 kmc_tmp > kmc.log 2>&1
"$TOOLS/bin/kmc_dump" k151 kmers.tsv
"$TOOLS/srf/srf" -p "$STRAIN" kmers.tsv > satellite_units.fa 2> srf.log
[[ -s satellite_units.fa ]] || { echo 'SRF found no motifs; review logs/thresholds' >&2; exit 1; }
# Repeat each circular motif to >=5 kb and >=3 copies for alignment. This
# permits matches of at least two units even if the alignment is clipped.
python3 - <<'PY'
from pathlib import Path
lines = Path('satellite_units.fa').read_text().splitlines()
with open('satellite_units.tsv', 'w') as sizes, open('satellite_tandems.fa', 'w') as tandems:
    for entry in '\n'.join(lines).split('>')[1:]:
        header, *seq = entry.splitlines()
        name = header.split()[0]
        unit = ''.join(seq)
        assert unit and set(unit) <= set('ACGTacgt'), name
        print(name, len(unit), sep='\t', file=sizes)
        print('>' + name, unit * max(3, (5000 + len(unit) - 1) // len(unit)), sep='\n', file=tandems)
PY
# Query is the assembly, so PAF columns 1,3,4 are already assembly BED.
"$TOOLS/minimap2/minimap2" -t "$THREADS" -c -N50 -f1000 -r100,100 -K100M \
    satellite_tandems.fa "$FA" 2> minimap2.log \
    | awk 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{unit[$1]=$2; next}
        ($6 in unit) && $11>0 && 100*$10>=85*$11 && $4-$3>=1000 && $9-$8>=2*unit[$6] {print $1,$3,$4,$6}' \
        satellite_units.tsv - > satellite_hits.bed
# Do not bridge unsupported gaps. Keep >=10 kb contiguous union of hits.
cut -f1-3 satellite_hits.bed | sort_bed | bedtools merge -i - \
    | awk '$3-$2>=10000' > satellite_arrays.bed

# Legacy GRCr8 windows are broad context, not centromere boundary calls.
# Expand no coordinates: use only the chain-aligned parts of those windows.
python3 "$REPO/scripts/project_reference_windows.py" "$REPO/scripts/centromere_reference_windows.bed" "$CHAIN" \
    | sort_bed | bedtools merge -i - > projected_windows.bed
if [[ -s satellite_arrays.bed && -s projected_windows.bed ]]; then
    bedtools intersect -sorted -u -a satellite_arrays.bed -b projected_windows.bed > anchor_overlapping_arrays.bed
else
    : > anchor_overlapping_arrays.bed
fi
read -r LOW HIGH BASELINE_BP < <(awk 'NR==2 {print $3,$4,$7}' "$DEPTH/depth_summary.tsv")
for set in deepvariant bcftools concordant; do
    awk -F '\t' -v s="$STRAIN" 'BEGIN{OFS=FS} NR>1 && $2==s {print $3,$4-1,$4,$5,$6,$7}' \
        "$REPO/results/autosomal_cohort/${set}_candidates.tsv" | sort_bed > "$set.candidates.bed"
    [[ -s "$set.candidates.bed" ]]
done

printf 'strain\tscenario\tarray_intervals\tarray_bp\tnew_unmasked_bp\tnew_depth_callable_bp\tbaseline_callable_bp\tset\tbaseline_calls\texcluded_calls\tremaining_calls\n' > sensitivity.tsv
for scenario in satellite_arrays anchor_overlapping_arrays; do
    mask="$scenario.bed"
    : > "$scenario.new_unmasked.bed"
    if [[ -s $mask ]]; then
        bedtools intersect -sorted -a "$DEPTH/unmasked.bed" -b "$mask" > "$scenario.new_unmasked.bed"
    fi
    # Measure callable bases with the same filters and depth bounds as before.
    lost_bp=0
    if [[ -s "$scenario.new_unmasked.bed" ]]; then
        lost_bp=$(samtools view -u -M -L "$scenario.new_unmasked.bed" "$BAM" \
            | samtools depth -b "$scenario.new_unmasked.bed" -q 20 -Q 20 -G SUPPLEMENTARY - \
            | awk -v lo="$LOW" -v hi="$HIGH" '$3>=lo && $3<=hi {n++} END{printf "%.0f\n",n}')
    fi
    read -r mask_n mask_bp < <(awk '{n+=$3-$2} END{printf "%d %.0f\n",NR,n}' "$mask")
    new_bp=$(awk '{n+=$3-$2} END{printf "%.0f\n",n}' "$scenario.new_unmasked.bed")
    [[ $lost_bp -le $new_bp && $lost_bp -le $BASELINE_BP ]]
    for set in deepvariant bcftools concordant; do
        : > "$scenario.$set.excluded.bed"
        if [[ -s $mask ]]; then
            bedtools intersect -sorted -u -a "$set.candidates.bed" -b "$mask" > "$scenario.$set.excluded.bed"
        fi
        before=$(wc -l < "$set.candidates.bed")
        removed=$(wc -l < "$scenario.$set.excluded.bed")
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
            "$STRAIN" "$scenario" "$mask_n" "$mask_bp" "$new_bp" "$lost_bp" "$BASELINE_BP" \
            "$set" "$before" "$removed" "$((before-removed))" >> sensitivity.tsv
    done
done
awk '1' sensitivity.tsv
