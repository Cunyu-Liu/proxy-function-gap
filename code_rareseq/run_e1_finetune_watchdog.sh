#!/bin/bash
# Watchdog for the LoRA continuation matrix. Polls the live driver PID; when the driver
# exits without ALL_DONE, cleans stale CUDA locks whose owner PID is dead and relaunches
# the idempotent recovery driver (run_e1_finetune_recovery.sh), which completes the
# deadline-critical LoRA five-fold matrix before the resource-hungry full probe.
# Hard verification/summary/selection failures are NOT auto-retried; they stop the
# watchdog for human review. Usage: nohup bash run_e1_finetune_watchdog.sh <driver_pid> &
set -uo pipefail
LOGDIR=/home/ProxyFunctionGap/logs
W=/home/ProxyFunctionGap/code_rareseq
STATUS=$LOGDIR/e1_finetune_continuation.status
WLOG=$LOGDIR/e1_finetune_watchdog.log
WATCH_LOCK=$LOGDIR/e1_finetune_watchdog.lock
CUR_PID=${1:?usage: run_e1_finetune_watchdog.sh <driver_pid>}
MAX_RESTARTS=30
SLEEP=300
STOP_DATE=2027-01-06
mkdir -p "$LOGDIR"
if ! mkdir "$WATCH_LOCK" 2>/dev/null; then
  PREV_PID=$(awk '{print $2}' "$WATCH_LOCK/owner" 2>/dev/null)
  if [ -n "$PREV_PID" ] && kill -0 "$PREV_PID" 2>/dev/null; then
    echo "WATCHDOG_ALREADY_RUNNING owner=$(cat "$WATCH_LOCK/owner" 2>/dev/null)" >&2; exit 1
  fi
  rm -f "$WATCH_LOCK/owner"; rmdir "$WATCH_LOCK" 2>/dev/null
  mkdir "$WATCH_LOCK" 2>/dev/null || { echo "WATCHDOG_LOCK_RACE" >&2; exit 1; }
fi
echo "$HOSTNAME $$ $(date -Is)" > "$WATCH_LOCK/owner"
trap 'rm -f "$WATCH_LOCK/owner"; rmdir "$WATCH_LOCK" 2>/dev/null' EXIT
echo $$ > "$LOGDIR/e1_finetune_watchdog.pid"
RESTARTS=0
log() { echo "$(date -Is) $*" >> "$WLOG"; }
driver_alive() {
  kill -0 "$1" 2>/dev/null && tr '\0' ' ' < "/proc/$1/cmdline" 2>/dev/null | grep -q "e1_finetune"
}
clean_stale_locks() {
  local L OWNER_PID
  for L in "$LOGDIR/e1_lora_cuda.lock" "$LOGDIR/e1_finetune_cuda_train.lock"; do
    [ -d "$L" ] || continue
    OWNER_PID=$(awk '{print $3}' "$L/owner" 2>/dev/null)
    if [ -n "$OWNER_PID" ] && ! kill -0 "$OWNER_PID" 2>/dev/null; then
      log "STALE_LOCK_CLEANED $L owner_pid=$OWNER_PID"
      rm -f "$L/owner"; rmdir "$L" 2>/dev/null
    else
      log "LOCK_OWNER_ALIVE $L owner_pid=${OWNER_PID:-unknown} (left untouched)"
    fi
  done
  L=$LOGDIR/e1_finetune_recovery.lock
  if [ -d "$L" ]; then
    OWNER_PID=$(awk '{print $2}' "$L/owner" 2>/dev/null)
    if [ -n "$OWNER_PID" ] && ! kill -0 "$OWNER_PID" 2>/dev/null; then
      log "STALE_LOCK_CLEANED $L owner_pid=$OWNER_PID"
      rm -f "$L/owner"; rmdir "$L" 2>/dev/null
    fi
  fi
}
log "WATCHDOG_START pid=$$ monitoring_driver=$CUR_PID max_restarts=$MAX_RESTARTS stop_date=$STOP_DATE"
while true; do
  if [ "$(date +%F)" \> "$STOP_DATE" ] || [ "$(date +%F)" = "$STOP_DATE" ]; then
    log "WATCHDOG_STOP_DATE_REACHED"; exit 0
  fi
  if driver_alive "$CUR_PID"; then
    sleep "$SLEEP"; continue
  fi
  TOKEN=""
  [ -r "$STATUS" ] && read -r TOKEN _ < "$STATUS"
  log "DRIVER_EXITED pid=$CUR_PID status_token=${TOKEN:-NONE}"
  case "$TOKEN" in
    ALL_DONE|CAFA_V2_LAUNCHED)
      log "WATCHDOG_DONE matrix completed"; exit 0 ;;
    SELECTION_MISSING|PROBE_EXPS_MISSING|CONTINUATION_VERIFY_FAILED|CONTINUATION_SUMMARY_FAILED|MATRIX_VERIFY_FAILED|MATRIX_RELEASE_FAILED)
      log "WATCHDOG_STOPPED hard failure needs human review: $TOKEN"; exit 1 ;;
  esac
  if [ "$RESTARTS" -ge "$MAX_RESTARTS" ]; then
    log "WATCHDOG_STOPPED restart budget exhausted ($MAX_RESTARTS)"; exit 1
  fi
  clean_stale_locks
  RESTARTS=$((RESTARTS + 1))
  nohup bash "$W/run_e1_finetune_recovery.sh" >"$LOGDIR/e1_finetune_recovery.nohup.$RESTARTS.log" 2>&1 &
  CUR_PID=$!
  log "RECOVERY_LAUNCHED attempt=$RESTARTS pid=$CUR_PID prior_token=${TOKEN:-NONE}"
  sleep "$SLEEP"
done