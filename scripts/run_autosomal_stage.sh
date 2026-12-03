#!/bin/bash
#SBATCH -A ACF-UTHSC0013
#SBATCH -p campus
#SBATCH --qos campus
#SBATCH -N 1

# Run one SLURM phase using a snapshot of the strain-parameterized pilot scripts.
set -euo pipefail
export LC_ALL=C
[[ $# == 3 ]] || { echo "Use: $0 STRAIN RUN_DIR call|segdup|finish" >&2; exit 1; }
export STRAIN=$1
RUN=$(realpath "$2")
HERE="$RUN/scripts"

step() {
    local name=$1 script=$2
    shift 2
    mkdir "$RUN/$name" # Refuse to mix a retry with partial output.
    SCRATCH="$RUN/$name" bash "$HERE/$script" "$@"
    local dirs=("$RUN/$name"/*/)
    [[ ${#dirs[@]} == 1 && -d ${dirs[0]} ]] || { echo "Expected one output directory for $name" >&2; exit 1; }
    realpath "${dirs[0]}" > "$RUN/$name.path"
}
previous() {
    local path
    read -r path < "$RUN/$1.path"
    [[ -d $path ]] || { echo "Missing output directory: $path" >&2; return 1; }
    printf '%s\n' "$path"
}

case "$3" in
    call)
        step call pilot_bn_lx_cub_bcftools.sh
        ;;
    segdup)
        step segdup pilot_bn_lx_cub_segdup.sh "$(previous call)"
        ;;
    finish)
        call=$(previous call)
        sd=$(previous segdup)
        step ab pilot_bn_lx_cub_allele_balance.sh "$call" "$sd"
        step repeat pilot_bn_lx_cub_repeatmasker.sh "$(previous ab)" "$sd"
        step depth pilot_bn_lx_cub_depth.sh "$(previous repeat)"
        step caller_sets report_bn_lx_cub_caller_sets.sh "$call" "$sd" "$(previous ab)" "$(previous repeat)" "$(previous depth)"
        sets=$(previous caller_sets)

        # Publish only after all three caller sets finish liftOver and annotation.
        tmp=$(mktemp -d "$RUN/.deliverables.XXXXXX")
        cp "$sets/caller_waterfall.tsv" "$(previous depth)/depth_summary.tsv" "$tmp/"
        for set in deepvariant bcftools concordant; do
            step "lift_$set" pilot_bn_lx_cub_liftover.sh "$sets" "$set"
            lift=$(previous "lift_$set")
            step "genes_$set" pilot_bn_lx_cub_gene_overlap.sh "$lift"
            genes=$(previous "genes_$set")
            mkdir "$tmp/$set"
            cp "$lift/$STRAIN.autosomal_candidates.assembly.vcf.gz" "$tmp/$set/candidates.assembly.vcf.gz"
            cp "$lift/$STRAIN.autosomal_candidates.assembly.vcf.gz.csi" "$tmp/$set/candidates.assembly.vcf.gz.csi"
            cp "$lift/candidate_calls.tsv" "$lift/liftover_counts.tsv" "$tmp/$set/"
            cp "$genes/candidate_gene_overlaps.tsv" "$genes/overlapping_genes.tsv" "$genes/gene_overlap_counts.tsv" "$tmp/$set/"
        done
        mv -T "$tmp" "$RUN/deliverables"
        echo "Deliverables: $RUN/deliverables"
        ;;
    *) echo "Invalid phase: $3" >&2; exit 1 ;;
esac
