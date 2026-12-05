#!/bin/bash
# Recovery driver: launched ONLY by run_e1_finetune_watchdog.sh after the continuation
# driver (run_e1_finetune_continuation.sh) exits without ALL_DONE. Never edit or run
# concurrently with a live continuation driver; all runs are idempotent via
# .train_complete/.eval_complete/.retention_complete markers and per-task .complete skips.
# Phase order differs from the continuation driver on purpose: the deadline-critical
# LoRA five-fold matrix (fold0 seeds0-2 + folds1-4 x seed0) is completed, independently
# verified and compact-released BEFORE the full-capacity probe, because the probe's
# admission gates (16 GiB free GPU, 12 GiB host headroom) can be starved for >24h by
# co-tenant GPU usage and the 60 GiB container's shared-memory footprint. Admission
# gates, locks, training contract and retention policy are identical to the continuation
# driver; no scientific protocol is changed. Recovery logs use e1_recovery_* names so
# the original continuation logs are never truncated.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
export HF_HOME=/root/hf_home HF_HUB_OFFLINE=1
W=/home/ProxyFunctionGap/code_rareseq
E0=/root/rareseq/data/e0
ROOT=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/e1_rnafm_finetune_strict3train_p20
LOGDIR=/home/ProxyFunctionGap/logs
LOG=$LOGDIR/experiments.jsonl
STATUS=$LOGDIR/e1_finetune_continuation.status
SELECTION=$ROOT/fold0_lora_rank_selection.json
CUDA_LOCK=$LOGDIR/e1_finetune_cuda_train.lock
PROBE_EXPS=$E0/probe_exps.txt
RECOVERY_LOCK=$LOGDIR/e1_finetune_recovery.lock
mkdir -p "$ROOT" "$LOGDIR"
cd "$W" || exit 1
if ! mkdir "$RECOVERY_LOCK" 2>/dev/null; then
  echo "RECOVERY_ALREADY_RUNNING owner=$(cat "$RECOVERY_LOCK/owner" 2>/dev/null)" >&2; exit 1
fi
echo "$HOSTNAME $$ $(date -Is)" > "$RECOVERY_LOCK/owner"
trap 'rm -f "$RECOVERY_LOCK/owner"; rmdir "$RECOVERY_LOCK" 2>/dev/null' EXIT
COMMON=(train --windows-dir "$E0/windows" --neg-dir "$E0/neg"
  --positives-audit "$E0/positives_audit.tsv" --split-clstr "$E0/splits/clusters.id90.clstr"
  --exps-file "$E0/main_exps.txt" --tracks neg1c,neg2
  --epochs 1000 --patience 20 --min-delta 1e-4 --batch 256
  --data-version e0-v2-id90-strict3train-main --log "$LOG")

resource_gate() {
  local LABEL=$1 MIN_FREE=$2 MIN_HOST_KIB=${3:-12582912} FREE_MIB AVAIL_KIB ATTEMPT
  local CG=/sys/fs/cgroup/memory LIMIT USED INACTIVE CG_KIB
  for ATTEMPT in $(seq 1 288); do
    FREE_MIB=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
    AVAIL_KIB=$(awk '/MemAvailable:/ {print $2}' /proc/meminfo)
    # The training container counts shared-memory files against its 60 GiB limit.
    if [ -r "$CG/memory.limit_in_bytes" ]; then
      read -r LIMIT < "$CG/memory.limit_in_bytes"
      read -r USED < "$CG/memory.usage_in_bytes"
      INACTIVE=$(awk '$1 == "total_inactive_file" {print $2}' "$CG/memory.stat")
      CG_KIB=$(( (LIMIT - USED) / 1024 + INACTIVE / 1024 ))
      if (( CG_KIB < AVAIL_KIB )); then AVAIL_KIB=$CG_KIB; fi
    fi
    if [ "$FREE_MIB" -ge "$MIN_FREE" ] && [ "$AVAIL_KIB" -ge "$MIN_HOST_KIB" ]; then
      echo "RESOURCE_OK $LABEL free_mib=$FREE_MIB mem_available_kib=$AVAIL_KIB required_host_kib=$MIN_HOST_KIB"; return 0
    fi
    echo "RESOURCE_WAIT $LABEL attempt=$ATTEMPT free_mib=$FREE_MIB mem_available_kib=$AVAIL_KIB required_host_kib=$MIN_HOST_KIB"; sleep 300
  done
  echo "RESOURCE_BLOCKED $LABEL" >&2; return 1
}
cuda_lock_acquire() {
  local LABEL=$1 ATTEMPT
  for ATTEMPT in $(seq 1 288); do
    if mkdir "$CUDA_LOCK" 2>/dev/null; then echo "$LABEL $HOSTNAME $$" > "$CUDA_LOCK/owner"; return 0; fi
    echo "CUDA_LOCK_WAIT $LABEL attempt=$ATTEMPT owner=$(cat "$CUDA_LOCK/owner" 2>/dev/null)"; sleep 300
  done
  return 1
}
storage_gate() {
  local MODE=$1 EXPS=$2 ATTEMPT TASKS PER FREE REQUIRED
  TASKS=$(( $(wc -l < "$EXPS") * 2 ))
  if [ "$MODE" = full ]; then PER=420000000; else PER=4000000; fi
  REQUIRED=$((TASKS * PER + 21474836480))
  for ATTEMPT in $(seq 1 36); do
    FREE=$(df -B1 "$ROOT" | awk 'NR==2 {print $4}')
    if [ "$FREE" -ge "$REQUIRED" ]; then echo "STORAGE_OK tasks=$TASKS free=$FREE required=$REQUIRED"; return 0; fi
    echo "STORAGE_WAIT tasks=$TASKS attempt=$ATTEMPT free=$FREE required=$REQUIRED"; sleep 300
  done
  return 1
}
train_run() {
  local MODE=$1 FOLD=$2 SEED=$3 RANK=$4 DIR=$5 LR=3e-4 MIN_FREE=6144 LOGFILE=$6 EXPS=${7:-$E0/main_exps.txt}
  # Measured at batch 256: LoRA reserves 2576 MiB, CAFA3 at most 1084 MiB
  # on its largest library. Leave room for both CUDA contexts at admission.
  local CUDA_LOCK=$LOGDIR/e1_lora_cuda.lock
  if [ "$MODE" = full ]; then
    LR=1e-5; MIN_FREE=16000; CUDA_LOCK=$LOGDIR/e1_finetune_cuda_train.lock
  fi
  local MIN_HOST_KIB=12582912
  # A full production epoch with the 292-task fold cache peaked at 2.50 GiB RSS.
  # Four GiB admits a warm single-fold LoRA run with 1.50 GiB of host headroom.
  if [ -f "$DIR/.train_complete" ]; then echo "SKIP train $DIR"; return 0; fi
  if [ "$MODE" = lora ] && [ "$EXPS" = "$E0/main_exps.txt" ]; then
    local CACHE_PATH
    CACHE_PATH=$("$PY" - "$E0" "$EXPS" "$FOLD" <<'PYTHON'
from pathlib import Path
from types import SimpleNamespace
import sys
from e1_finetune import LOADER_CACHE_ROOT, _loader_cache_key
base, experiments, fold = sys.argv[1:]
args = SimpleNamespace(split_clstr=base + "/splits/clusters.id90.clstr", exps_file=experiments,
                       positives_audit=base + "/positives_audit.tsv", neg_dir=base + "/neg",
                       windows_dir=base + "/windows")
print(Path(LOADER_CACHE_ROOT) / f"tasks_{_loader_cache_key(args)}_f{fold}.pkl")
PYTHON
    ) || return 1
    if [ -f "$CACHE_PATH" ]; then MIN_HOST_KIB=4194304; fi
  fi
  storage_gate "$MODE" "$EXPS" || return 1
  resource_gate "train_f${FOLD}_s${SEED}_${MODE}" "$MIN_FREE" "$MIN_HOST_KIB" || return 1
  cuda_lock_acquire "train_f${FOLD}_s${SEED}_${MODE}" || return 1
  if ! resource_gate "locked_train_f${FOLD}_s${SEED}_${MODE}" "$MIN_FREE" "$MIN_HOST_KIB"; then
    rm -f "$CUDA_LOCK/owner"; rmdir "$CUDA_LOCK" 2>/dev/null; return 1
  fi
  if ! storage_gate "$MODE" "$EXPS"; then
    rm -f "$CUDA_LOCK/owner"; rmdir "$CUDA_LOCK" 2>/dev/null; return 1
  fi
  echo "TRAIN_START $DIR $(date -Is)"
  "$PY" e1_finetune.py "${COMMON[@]}" --mode "$MODE" --folds "$FOLD" --seed "$SEED" \
    --encoder-lr "$LR" --lora-r "$RANK" --exps-file "$EXPS" --out "$DIR" >"$LOGFILE" 2>&1
  local RC=$?
  rm -f "$CUDA_LOCK/owner"; rmdir "$CUDA_LOCK" 2>/dev/null || RC=1
  echo "TRAIN_END $DIR rc=$RC $(date -Is)"; return "$RC"
}
eval_run() {
  local DIR=$1 LOGFILE=$2 RC MIN_FREE=12000
  # Rank-16 LoRA validation at batch 256 on 101-nt windows reserved 1530 MiB.
  local CUDA_LOCK=$LOGDIR/e1_finetune_cuda_train.lock
  if [[ "$DIR" == *lora* ]]; then MIN_FREE=5120; CUDA_LOCK=$LOGDIR/e1_lora_cuda.lock; fi
  if [ ! -f "$DIR/.eval_complete" ]; then
    resource_gate "eval_${DIR##*/}" "$MIN_FREE" || return 1
    cuda_lock_acquire "eval_${DIR##*/}" || return 1
    if ! resource_gate "locked_eval_${DIR##*/}" "$MIN_FREE"; then
      rm -f "$CUDA_LOCK/owner"; rmdir "$CUDA_LOCK" 2>/dev/null; return 1
    fi
    echo "EVAL_START $DIR $(date -Is)"
    if [[ "$DIR" == *lora* ]]; then
      "$PY" e1_finetune.py evaluate --out "$DIR" --selection "$SELECTION" --log "$LOG" >"$LOGFILE" 2>&1
    else
      "$PY" e1_finetune.py evaluate --out "$DIR" --log "$LOG" >"$LOGFILE" 2>&1
    fi
    RC=$?
    rm -f "$CUDA_LOCK/owner"; rmdir "$CUDA_LOCK" 2>/dev/null || RC=1
    echo "EVAL_END $DIR rc=$RC $(date -Is)"; [ "$RC" -eq 0 ] || return "$RC"
  fi
  if [ -f "$DIR/.retention_complete" ]; then echo "SKIP retention $DIR"; return 0; fi
  "$PY" e1_finetune_verify.py --runs "$DIR" --require-eval \
    --out "$DIR/pre_retention_verification.json" >"$LOGFILE.pre_retention_verify" 2>&1 || return 1
  if [[ "$DIR" == *lora* ]]; then
    "$PY" e1_finetune_retention.py --run "$DIR" --verification "$DIR/pre_retention_verification.json" \
      --selection "$SELECTION" --log "$LOG" >"$LOGFILE.retention" 2>&1 || return 1
  else
    "$PY" e1_finetune_retention.py --run "$DIR" --verification "$DIR/pre_retention_verification.json" \
      --log "$LOG" >"$LOGFILE.retention" 2>&1 || return 1
  fi
}
lora_fold0_dir() {
  local SEED=$1 RANK
  if [ "$SEED" -eq 0 ]; then
    RANK=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["selected_rank"])' "$SELECTION")
    echo "$ROOT/f0_lora_r${RANK}_s0"
  else
    echo "$ROOT/f0_lora_s${SEED}"
  fi
}

echo "RECOVERY_START $(date -Is)" > "$STATUS"
[ -f "$SELECTION" ] || { echo "SELECTION_MISSING" > "$STATUS"; exit 1; }
[ -f "$PROBE_EXPS" ] || { echo "PROBE_EXPS_MISSING" > "$STATUS"; exit 1; }
RANK=$("$PY" -c 'import json,sys; print(json.load(open(sys.argv[1]))["selected_rank"])' "$SELECTION")
FOLD0_RUNS=""
for S in 0 1 2; do
  D=$(lora_fold0_dir "$S")
  LOGFILE=$LOGDIR/e1_recovery_f0_lora_s${S}.log
  train_run lora 0 "$S" "$RANK" "$D" "$LOGFILE.train" || { echo "FOLD0_TRAIN_FAILED s=$S" > "$STATUS"; exit 1; }
  eval_run "$D" "$LOGFILE.eval" || { echo "FOLD0_EVAL_FAILED s=$S" > "$STATUS"; exit 1; }
  FOLD0_RUNS="$FOLD0_RUNS,$D"
done
echo "FOLD0_LORA_READY rank=$RANK $(date -Is)" > "$STATUS"

# (1) Deadline-critical LoRA five-fold coverage first: folds 1-4 x seed0 (selected rank).
EXP_RUNS=""
for FOLD in 1 2 3 4; do
  DIR=$ROOT/f${FOLD}_lora_s0
  LOGFILE=$LOGDIR/e1_recovery_f${FOLD}_lora_s0.log
  train_run lora "$FOLD" 0 "$RANK" "$DIR" "$LOGFILE.train" || { echo "EXPANSION_TRAIN_FAILED f=$FOLD" > "$STATUS"; exit 1; }
  eval_run "$DIR" "$LOGFILE.eval" || { echo "EXPANSION_EVAL_FAILED f=$FOLD" > "$STATUS"; exit 1; }
  EXP_RUNS="$EXP_RUNS,$DIR"
done
echo "EXPANSION_DONE $(date -Is)" > "$STATUS"

# (2) Independent acceptance + compact release of the seven-run LoRA matrix, so the
# deadline-critical deliverable is verified and packaged even if the probe stays blocked.
MATRIX_RUNS="${FOLD0_RUNS#,},${EXP_RUNS#,}"
"$PY" e1_finetune_verify.py --runs "$MATRIX_RUNS" --require-eval --expected-rank "$RANK" \
  --out "$ROOT/lora_matrix_verification.json" >"$LOGDIR/e1_recovery_matrix_gate.log" 2>&1 \
  || { echo "MATRIX_VERIFY_FAILED" > "$STATUS"; exit 1; }
"$PY" e1_finetune_compact_release.py --verification "$ROOT/lora_matrix_verification.json" \
  --out "$ROOT/lora_matrix_compact_release.zip" >"$LOGDIR/e1_recovery_matrix_release.log" 2>&1 \
  || { echo "MATRIX_RELEASE_FAILED" > "$STATUS"; exit 1; }
echo "MATRIX_VERIFIED $(date -Is)" > "$STATUS"

# (3) Full capacity probe (R3): matched 12-experiment subset, fold0 x 3 seeds.
PROBE_RUNS=""
for SEED in 0 1 2; do
  DIR=$ROOT/f0_fullprobe_s${SEED}
  LOGFILE=$LOGDIR/e1_recovery_f0_fullprobe_s${SEED}.log
  train_run full 0 "$SEED" 8 "$DIR" "$LOGFILE.train" "$PROBE_EXPS" || { echo "PROBE_TRAIN_FAILED s=$SEED" > "$STATUS"; exit 1; }
  eval_run "$DIR" "$LOGFILE.eval" || { echo "PROBE_EVAL_FAILED s=$SEED" > "$STATUS"; exit 1; }
  PROBE_RUNS="$PROBE_RUNS,$DIR"
done
echo "PROBE_DONE $(date -Is)" > "$STATUS"

# (4) Full continuation verification and summary, identical contract to the original driver.
RUNS="${FOLD0_RUNS#,},${PROBE_RUNS#,},${EXP_RUNS#,}"
"$PY" e1_finetune_verify.py --runs "$RUNS" --require-eval --out "$ROOT/continuation_verification.json" \
  >"$LOGDIR/e1_finetune_continuation_gate.log" 2>&1 || { echo "CONTINUATION_VERIFY_FAILED" > "$STATUS"; exit 1; }
"$PY" e1_finetune_summary.py --continuation --root "$ROOT" --log "$LOG" >"$LOGDIR/e1_finetune_continuation_summary.log" 2>&1 || {
  echo "CONTINUATION_SUMMARY_FAILED" > "$STATUS"; exit 1; }
echo "ALL_DONE $(date -Is)" > "$STATUS"

nohup bash /home/ProxyFunctionGap/code_rareseq/run_cafa3_esmc_baselines_v2.sh \
  >"$LOGDIR/cafa3_v2_post_lora.log" 2>&1 &
echo "CAFA_V2_LAUNCHED $(date -Is)" >> "$STATUS"