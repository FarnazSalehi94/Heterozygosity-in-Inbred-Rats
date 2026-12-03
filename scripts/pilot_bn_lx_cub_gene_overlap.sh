#!/bin/bash
#SBATCH -J bn_gene_overlap
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH -o /lustre/isaac24/scratch/fsalehi1/out/bn_gene_overlap_%j.o
#SBATCH -e /lustre/isaac24/scratch/fsalehi1/out/bn_gene_overlap_%j.e

# Annotate unique lifted candidates with all overlapping GRCr8 gene spans.
set -euo pipefail
module load bedtools2/2.30.0
export LC_ALL=C
[[ $# == 1 ]] || { echo "Use: $0 LIFTOVER_PILOT_DIR" >&2; exit 1; }
LIFT=$(realpath "$1")
PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
GFF="$PROJECT/sex_chrom_analysis/GCF_036323735.1_GRCr8_genomic.gff"
for f in "$GFF" "$PROJECT/GRCr8.fa.fai" "$LIFT/grcr8_gene_targets.bed" "$LIFT/candidate_calls.tsv"; do
    [[ -f "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }
done
STRAIN=${STRAIN:-BN_Lx_Cub}
OUT=$(mktemp -d "$SCRATCH/${STRAIN}_genes_${SLURM_JOB_ID:-local}.XXXXXX")
echo "Results: $OUT"
cd "$OUT"

# Get accession-to-chromosome names from GFF region rows; require lengths
# to match GRCr8. Convert gene and pseudogene spans from GFF to BED.
awk 'BEGIN{FS=OFS="\t"}
    FILENAME==ARGV[1]{size[$1]=$2; next}
    /^#!genome-build-accession/ && /GCF_036323735\.1$/ {build=1; next}
    $3=="region" {
        if ($1 !~ /^NC_/) next
        for (i=1; i<=split($9,a,";"); i++) if (a[i] ~ /^chromosome=([1-9]|1[0-9]|20)$/) {
            c="grcr8#1#chr" substr(a[i],12)
            if ($4!=1 || $5!=size[c] || c in seen) {bad=1; exit}
            name[$1]=c; seen[c]=1; ++n
        }
        next
    }
    ($1 in name) && ($3=="gene" || $3=="pseudogene") {
        id=gene=symbol=type="."
        for (i=1; i<=split($9,a,";"); i++) {
            if (a[i] ~ /^ID=/) id=substr(a[i],4)
            if (a[i] ~ /^gene=/) symbol=substr(a[i],6)
            if (a[i] ~ /^gene_biotype=/) type=substr(a[i],14)
            if (a[i] ~ /^Dbxref=/ && match(a[i],/GeneID:[0-9]+/)) gene=substr(a[i],RSTART+7,RLENGTH-7)
        }
        if (id=="." || $4<1 || $5<$4 || $5>size[name[$1]]) {bad=1; exit}
        print name[$1],$4-1,$5,$1,id,gene,symbol,type,$7
    }
    END{if (bad || !build || n!=20) {print "GRCr8 GFF and reference check failed" > "/dev/stderr"; exit 1}}' \
    "$PROJECT/GRCr8.fa.fai" "$GFF" | sort -k1,1 -k2,2n -k3,3n > grcr8_genes.bed
sort -k1,1 -k2,2n "$LIFT/grcr8_gene_targets.bed" > grcr8_candidates.sorted.bed
bedtools intersect -wa -wb -sorted -a grcr8_candidates.sorted.bed -b grcr8_genes.bed > overlaps.bed

# Report gene spans (not only exons); preserve all gene hits per candidate.
{
    printf 'variant_id\tstrain\tcontig\tpos1\tref\talt\tgrcr8_contig\tgrcr8_pos1\trefseq_accession\tgff_gene_id\tncbi_gene_id\tgene_symbol\tgene_biotype\tgene_strand\tgene_start1\tgene_end1\n'
    awk 'BEGIN{FS=OFS="\t"} FILENAME==ARGV[1]{if(FNR>1) call[$1]=$2 FS $3 FS $4 FS $5 FS $6; next}
        {if (!($4 in call)) exit 1; print $4,call[$4],$1,$3,$8,$9,$10,$11,$12,$13,$6+1,$7}' \
        "$LIFT/candidate_calls.tsv" overlaps.bed
} > candidate_gene_overlaps.tsv
{
    printf 'refseq_accession\tgff_gene_id\tncbi_gene_id\tgene_symbol\tgene_biotype\tgene_strand\tgene_start1\tgene_end1\tunique_candidates\n'
    awk 'BEGIN{FS=OFS="\t"} NR>1 {
        k=$9 FS $10 FS $11 FS $12 FS $13 FS $14 FS $15 FS $16
        if (!seen[k,$1]++) n[k]++
    } END{for(k in n) print k,n[k]}' candidate_gene_overlaps.tsv | sort -k1,1 -k7,7n -k2,2
} > overlapping_genes.tsv
awk 'BEGIN{FS=OFS="\t"; print "metric","count"}
    FILENAME==ARGV[1]{n++; next}
    FILENAME==ARGV[2]{if(FNR>1){seen[$1]=1; pairs++}; next}
    FNR>1{genes++} END{for(v in seen) intragenic++;
    print "unique_mapped_candidates",n+0; print "candidates_overlapping_genes",intragenic+0;
    print "candidates_without_gene_overlap",n-intragenic; print "candidate_gene_pairs",pairs+0;
    print "unique_overlapping_genes",genes+0}' grcr8_candidates.sorted.bed candidate_gene_overlaps.tsv overlapping_genes.tsv > gene_overlap_counts.tsv
awk '1' gene_overlap_counts.tsv
