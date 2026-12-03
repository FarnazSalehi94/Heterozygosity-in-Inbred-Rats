#!/bin/bash
# Submit one strain as three dependent campus jobs. Do not submit a cohort array yet.
set -euo pipefail
[[ $# == 1 && $1 =~ ^[A-Za-z0-9_]+$ ]] || { echo "Use: $0 STRAIN" >&2; exit 1; }
STRAIN=$1
ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd)
export PROJECT=${PROJECT:-/lustre/isaac24/proj/UTHSC0013/farnaz}
export RATTY=${RATTY:-/lustre/isaac24/proj/UTHSC0013/guarracino/ratty}
SCRATCH=${SCRATCH:-/lustre/isaac24/scratch/fsalehi1/out}
DIR="$PROJECT/deepvariant/assembly_to_reads/$STRAIN"
for f in "$DIR/$STRAIN.pri.fa"{,.fai} "$DIR/$STRAIN.sorted.bam"{,.bai} \
    "$DIR/${STRAIN}_hmm_flagger_outputs/${STRAIN}_final_flagger_prediction.bed" \
    "$RATTY/partitions/$STRAIN.pri."{partitions.tsv,mapping.paf} \
    "$PROJECT/deepvariant/segdup_removal/minimap2/$STRAIN.asm_to_ref.chain"; do
    [[ -s "$f" ]] || { echo "Missing input: $f" >&2; exit 1; }
done
[[ -s "$DIR/$STRAIN.deepvar.vcf.gz" || -s "$DIR/$STRAIN.deepvar.vcf" ]] || { echo "Missing DeepVariant VCF for $STRAIN" >&2; exit 1; }

RUN=$(mktemp -d "$SCRATCH/${STRAIN}_autosomal.XXXXXX")
printf 'Run directory: %s\n' "$RUN"
mkdir "$RUN/scripts"
# Snapshot only the scripts used by this workflow so queued jobs see fixed code.
cp "$ROOT/scripts/"{run_autosomal_stage.sh,report_bn_lx_cub_caller_sets.sh} "$RUN/scripts/"
for step in bcftools segdup allele_balance repeatmasker depth liftover gene_overlap; do
    cp "$ROOT/scripts/pilot_bn_lx_cub_$step.sh" "$RUN/scripts/"
done
(cd "$RUN/scripts" && sha256sum ./*.sh) > "$RUN/scripts.sha256"
printf 'phase\tjob_id\n' > "$RUN/jobs.tsv"

submit() {
    local stage=$1 time=$2 cpus=$3 memory=$4 raw id
    shift 4
    raw=$(sbatch --parsable --job-name="${STRAIN}_$stage" --time="$time" --cpus-per-task="$cpus" --mem="$memory" \
        --chdir="$RUN" --output="$RUN/$stage.%j.o" --error="$RUN/$stage.%j.e" "$@" \
        "$RUN/scripts/run_autosomal_stage.sh" "$STRAIN" "$RUN" "$stage")
    id=${raw%%;*}
    [[ $id =~ ^[0-9]+$ ]] || { echo "Unexpected sbatch response: $raw" >&2; return 1; }
    printf '%s\t%s\n' "$stage" "$id" >> "$RUN/jobs.tsv"
    printf '%s\n' "$id"
}
call=$(submit call 06:00:00 8 24G)
sd=$(submit segdup 24:00:00 24 88G --dependency="afterok:$call" --kill-on-invalid-dep=yes)
submit finish 24:00:00 48 128G --dependency="afterok:$sd" --kill-on-invalid-dep=yes >/dev/null
awk '1' "$RUN/jobs.tsv"
