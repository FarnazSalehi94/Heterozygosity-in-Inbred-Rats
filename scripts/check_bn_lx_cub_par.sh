#!/bin/bash
#SBATCH -J bn_par_check
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_par_check_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_par_check_%j.e

# Read-only audit of candidate X–Y homology, not a mask generator.
set -euo pipefail
module load samtools/1.16.1-gcc
export LC_ALL=C

STRAIN=BN_Lx_Cub
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
RATTY=${RATTY:-/lustre/isaac24/proj/UTHSC0013/guarracino/ratty}
MINIMAP2=${MINIMAP2:-$PROJECT/tools/minimap2/minimap2}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
FA="$DIR/$STRAIN.pri.fa"
SOURCE="$RATTY/assemblies/$STRAIN/$STRAIN.pri.fa.gz"
BAM="$DIR/$STRAIN.sorted.bam"
MAPPING="$RATTY/partitions/$STRAIN.pri.mapping.paf"
PARTITIONS="$RATTY/partitions/$STRAIN.pri.partitions.tsv"
TEL_KMERS="$RATTY/telomeres/$STRAIN.pri.telo.tsv"
REF_XY="$PROJECT/sex_chrom_analysis/FP_analysis/chrXY_alignment.paf"
for file in "$FA" "$FA.fai" "$SOURCE" "$SOURCE.fai" "$SOURCE.gzi" \
    "$BAM" "$BAM.bai" "$MAPPING" "$PARTITIONS" "$TEL_KMERS" "$REF_XY"; do
    [[ -s "$file" ]] || { echo "Missing input: $file" >&2; exit 1; }
done
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_PAR_check.XXXXXX")
echo "Results: $OUT"

# Candidate X contigs at the low-coordinate GRCr8 X end, plus the opposite tip.
# Candidate Y regions: projected high-coordinate Y end +/- flanks, and the opposite end.
X=(ptg000136l ptg000283l ptg000141l ptg000015l:5527724-6527723)
Y=(ptg000035l:2780001-4300000 ptg000093l:1-1951396)
CONTIGS='ptg000136l|ptg000283l|ptg000141l|ptg000015l|ptg000035l|ptg000093l'
awk -v ids="^($CONTIGS)$" '$1 ~ ids' "$PARTITIONS" > "$OUT/partitions.tsv"
awk -v ids="^($CONTIGS)$" '$1 ~ ids' "$TEL_KMERS" > "$OUT/telomere_hits.tsv"
# Columns 10–11 of the ratty partition PAF are not used to estimate base identity.
awk -v ids="^($CONTIGS)$" 'BEGIN{OFS="\t"} $1 ~ ids {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$12}' \
    "$MAPPING" > "$OUT/ratty_anchors.tsv"
# GRCr8 X–Y matches near the high-coordinate Y end, for context only.
awk 'BEGIN{OFS="\t"} $4>$2-1000000 && $11>=10000 {print $1,$3,$4,$5,$6,$8,$9,$10/$11,$11,$12}' \
    "$REF_XY" > "$OUT/grcr8_terminal_matches.tsv"

samtools faidx "$FA" "${X[@]}" > "$OUT/X.fa"
samtools faidx "$FA" "${Y[@]}" > "$OUT/Y.fa"
samtools faidx "$SOURCE" "${Y[@]}" > "$OUT/Y.source.fa"
printf 'fasta\tregion\tbases\tN_bases\n' > "$OUT/masking.tsv"
for kind in Y Y.source; do
    awk -v name="$kind" 'BEGIN{OFS="\t"} /^>/ {if (r!="") print name,r,l,n; r=substr($0,2); l=n=0; next}
        {l+=length($0); n+=gsub(/[Nn]/, "")} END{if (r!="") print name,r,l,n}' \
        "$OUT/$kind.fa" >> "$OUT/masking.tsv"
done
if cmp -s "$OUT/Y.fa" "$OUT/Y.source.fa"; then
    printf 'Extracted Y windows are identical between the mapped and source FASTAs.\n' > "$OUT/fasta_comparison.txt"
else
    printf 'Extracted Y windows differ between the mapped and source FASTAs.\n' > "$OUT/fasta_comparison.txt"
fi

# As in the earlier X–Y QC, align Y query to X target. Keep split/secondary
# matches for review; asm20 also shows diverged homology that asm5 can miss.
"$MINIMAP2" -t "${SLURM_CPUS_PER_TASK:-2}" -cx asm20 --eqx --secondary=yes -N 30 \
    "$OUT/X.fa" "$OUT/Y.fa" > "$OUT/Y_to_X.paf" 2> "$OUT/minimap2.log"
# Convert offsets from samtools faidx slice headers back to contig coordinates.
awk 'BEGIN{OFS="\t"; print "y_contig","y_start0","y_end0","strand","x_contig","x_start0","x_end0","paf_identity_pct","aligned_bp","mapq"}
    $11>=10000 && $10/$11>=0.85 {
        split($1,y,/[:-]/); split($6,x,/[:-]/);
        yo=(y[2] ? y[2]-1 : 0); xo=(x[2] ? x[2]-1 : 0);
        printf "%s\t%d\t%d\t%s\t%s\t%d\t%d\t%.2f\t%d\t%d\n",y[1],$3+yo,$4+yo,$5,x[1],$8+xo,$9+xo,100*$10/$11,$11,$12
    }' "$OUT/Y_to_X.paf" > "$OUT/xy_matches.tsv"

samtools view -H "$BAM" | awk '/^@PG/ && /PN:minimap2/' > "$OUT/bam_mapping_command.txt"
# Preselected representative hits and a Y flank; report legacy BAM evidence only.
printf 'contig\tstart1\tend1\treads_MAPQ20\tcovered_bases\tcoverage_pct\tmean_depth\tmean_baseQ\tmean_mapQ\n' > "$OUT/bam_coverage.tsv"
for region in ptg000035l:2500001-2600000 ptg000035l:3500001-3600000 \
    ptg000035l:3537587-3911732 ptg000035l:3905963-3983776 ptg000035l:4047029-4114353 \
    ptg000283l:9-378451 ptg000136l:762017-839904; do
    samtools coverage -q 20 -H -r "$region" "$BAM" >> "$OUT/bam_coverage.tsv"
done
