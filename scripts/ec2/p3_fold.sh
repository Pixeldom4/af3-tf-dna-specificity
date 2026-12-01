#!/bin/bash
# Fold the P3 (multi-seed) and SS (strand-swapped) jobs on the replica arm.
# Built by scripts/00_build_p3_strand.py, staged at s3://$BUCKET/p3/.
#
# Same container, model, server assets and XLA cache as replica_fold.sh, so
# these runs are the arm_b pipeline with only the field under test changed.
#
# Differences from replica_fold.sh:
#   * own paths only: /opt/p3_in, /opt/p3_out, /opt/logs/p3_*, /opt/state/p3_*
#   * a shared queue, units claimed with an atomic mkdir, so one slow unit
#     (LexA 202 aa, Rap1 246 aa, CAP 205 aa) does not idle the other GPUs
#   * units are small (<= UNIT jobs), for the same reason
#   * containers are NAMED p3_gpu<N>; kill by that name, never by image
#   * each finished unit is synced to S3 immediately
#   * idempotent: a job whose top-level summary_confidences.json exists is
#     skipped, so this can be re-run after an interruption
set -u
BUCKET=csb471-af3-217113048582
IN=/opt/p3_in
OUTD=/opt/p3_out
Q=/opt/state/p3_queue
UNIT=${UNIT:-6}
mkdir -p "$IN" "$OUTD" /opt/logs /opt/state /opt/xla_cache

aws s3 sync "s3://$BUCKET/p3/jobs" "$IN/jobs" --only-show-errors --delete
[ -d /opt/server_assets ] || cp -r /opt/replica/assets /opt/server_assets

NGPU=$(nvidia-smi -L 2>/dev/null | wc -l); [ "$NGPU" -lt 1 ] && NGPU=1
echo "GPUs visible: $NGPU"

# Build the queue: per (kind, TF), chunks of UNIT jobs not yet folded.
rm -rf "$Q" /opt/p3_work; mkdir -p "$Q" /opt/p3_work
todo=0; done_=0
while IFS=$'\t' read -r name kind tf rest; do
  [ "$name" = name ] && continue
  if [ -s "$OUTD/$name/${name,,}_summary_confidences.json" ] \
     || ls "$OUTD/$name"/*_summary_confidences.json >/dev/null 2>&1; then
    done_=$((done_+1)); continue
  fi
  echo "$kind $tf $name"; todo=$((todo+1))
done < "$IN/jobs/manifest.tsv" | sort > /opt/state/p3_todo.txt
todo=$(wc -l < /opt/state/p3_todo.txt)
echo "to fold: $todo"
awk -v U="$UNIT" '{k=$1"__"$2; n[k]++; c=int((n[k]-1)/U); print k"__"c, $1, $3}' \
  /opt/state/p3_todo.txt | while read -r unit kind name; do
    mkdir -p "/opt/p3_work/$unit"
    cp "$IN/jobs/$kind/$name.json" "/opt/p3_work/$unit/"
done
# Heaviest first: LexA, Rap1, CAP, then the rest.
ls /opt/p3_work | awk '{w=1} /LexA|Rap1/{w=4} /CAP_CRP/{w=3} {print w, $0}' \
  | sort -k1,1nr -k2 | awk '{print $2}' > /opt/state/p3_units.txt
echo "units: $(wc -l < /opt/state/p3_units.txt)"
[ "$todo" -eq 0 ] && { touch /opt/state/P3_DONE; echo nothing to do; exit 0; }
: > /opt/state/p3_times.tsv

worker() {
  local g="$1"
  while read -r unit; do
    mkdir "$Q/$unit" 2>/dev/null || continue          # claimed by another GPU
    local s; s=$(date +%s)
    echo "[gpu$g] $unit ($(ls /opt/p3_work/$unit | wc -l) jobs) start $(date -u +%T)"
    docker run --rm --name "p3_gpu$g" \
      -v /opt/p3_work:/root/af_work \
      -v "$OUTD":/root/af_output \
      -v /opt/af3-models:/root/models \
      -v /opt/server_assets:/opt/server_assets \
      -v /opt/xla_cache:/opt/xla_cache \
      --gpus "device=$g" alphafold3 python run_alphafold.py \
      --input_dir="/root/af_work/$unit" \
      --model_dir=/root/models --output_dir=/root/af_output \
      --norun_data_pipeline \
      --jax_compilation_cache_dir=/opt/xla_cache \
      > "/opt/logs/p3_${unit}.log" 2>&1
    local rc=$?
    printf '%s\t%s\t%s\tgpu%s\n' "$unit" "$rc" "$(( $(date +%s) - s ))" "$g" \
      >> /opt/state/p3_times.tsv
    echo "[gpu$g] $unit rc=$rc $(( $(date +%s) - s ))s"
    for f in /opt/p3_work/$unit/*.json; do
      n=$(basename "$f" .json)
      [ -d "$OUTD/$n" ] && aws s3 sync "$OUTD/$n" "s3://$BUCKET/p3/out/$n" --only-show-errors
    done
  done < /opt/state/p3_units.txt
  echo "[gpu$g] drained"
}
for g in $(seq 0 $((NGPU-1))); do worker "$g" & done
wait
aws s3 cp /opt/state/p3_times.tsv "s3://$BUCKET/p3/p3_times.tsv" --only-show-errors
n=$(ls "$OUTD" | wc -l)
echo "output dirs: $n / $(($(wc -l < $IN/jobs/manifest.tsv)-1))"
touch /opt/state/P3_DONE
echo "p3 finished at $(date -u +%T)"
