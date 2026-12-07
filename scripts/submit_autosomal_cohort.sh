#!/bin/bash
# Run the remaining strains as three per-strain dependent SLURM arrays.
set -euo pipefail
HERE=$(cd -- "$(dirname -- "$0")" && pwd)
MANIFEST=${1:-$HERE/cohort_remaining_strains.txt}
[[ $# -le 1 ]] || { echo "Use: $0 [STRAIN_MANIFEST]" >&2; exit 1; }
export PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
export RATTY=${RATTY:-/lustre/isaac24/proj/UTHSC0013/guarracino/ratty}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
mapfile -t strains < "$MANIFEST"
[[ ${#strains[@]} -gt 0 ]] || { echo 'Manifest is empty' >&2; exit 1; }
declare -A seen=()
for s in "${strains[@]}"; do
    [[ $s =~ ^[A-Za-z0-9_]+$ ]] || { echo "Invalid strain: $s" >&2; exit 1; }
    [[ ! ${seen[$s]+yes} ]] || { echo "Duplicate strain: $s" >&2; exit 1; }
    seen[$s]=1
    d="$PROJECT/deepvariant/assembly_to_reads/$s"
    for f in "$d/$s.pri.fa"{,.fai} "$d/$s.sorted.bam"{,.bai} \
        "$d/${s}_hmm_flagger_outputs/${s}_final_flagger_prediction.bed" \
        "$RATTY/partitions/$s.pri."{partitions.tsv,mapping.paf} \
        "$PROJECT/deepvariant/segdup_removal/minimap2/$s.asm_to_ref.chain"; do
        [[ -s $f ]] || { echo "Missing input: $f" >&2; exit 1; }
    done
    [[ -s "$d/$s.deepvar.vcf.gz" || -s "$d/$s.deepvar.vcf" ]] || { echo "Missing DeepVariant VCF: $s" >&2; exit 1; }
done

RUN=$(mktemp -d "$SCRATCH/rat_autosomal_cohort.XXXXXX")
echo "Cohort run: $RUN"
mkdir "$RUN/scripts" "$RUN/logs"
printf '%s\n' "${strains[@]}" > "$RUN/strains.txt"
for s in "${strains[@]}"; do mkdir "$RUN/$s"; done
cp "$HERE/"{run_autosomal_stage.sh,report_bn_lx_cub_caller_sets.sh} "$RUN/scripts/"
for step in bcftools segdup allele_balance repeatmasker depth liftover gene_overlap; do
    cp "$HERE/pilot_bn_lx_cub_$step.sh" "$RUN/scripts/"
done
(cd "$RUN/scripts" && sha256sum ./*.sh) > "$RUN/scripts.sha256"
printf 'phase\tjob_id\tmax_running\n' > "$RUN/jobs.tsv"
LAST=$((${#strains[@]} - 1))
submit() {
    local stage=$1 limit=$2 time=$3 cpus=$4 memory=$5 raw id
    shift 5
    raw=$(sbatch --parsable --job-name="rat_$stage" --array="0-$LAST%$limit" \
        --time="$time" --cpus-per-task="$cpus" --mem="$memory" \
        --chdir="$RUN" --output="$RUN/logs/$stage.%A_%a.o" --error="$RUN/logs/$stage.%A_%a.e" "$@" \
        "$RUN/scripts/run_autosomal_stage.sh" "$RUN" "$stage")
    id=${raw%%;*}
    [[ $id =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch response: $raw" >&2; return 1; }
    printf '%s\t%s\t%s\n' "$stage" "$id" "$limit" >> "$RUN/jobs.tsv"
    printf '%s\n' "$id"
}
call=$(submit call 4 06:00:00 8 24G)
sd=$(submit segdup 4 24:00:00 24 88G --dependency="aftercorr:$call" --kill-on-invalid-dep=yes)
submit finish 3 24:00:00 48 128G --dependency="aftercorr:$sd" --kill-on-invalid-dep=yes >/dev/null
awk '1' "$RUN/jobs.tsv"
