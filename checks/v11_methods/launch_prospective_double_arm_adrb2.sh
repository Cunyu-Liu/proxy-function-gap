#!/bin/bash
# ADRB2 prospective double-arm pipeline launcher.
# Order: postfreeze derived build (FIRST label access, guarded one-shot) -> prepare ->
# GPU extract with OOM wait-and-retry (initial attempt + <=5 retries, occupancy logged
# per attempt) -> CPU stages fit/dev_audit/replay/deploy/summarize.
# dev_audit rejection stops the pipeline before any test evaluation.
cd /home/proxy-function-gap || exit 1
export CUBLAS_WORKSPACE_CONFIG=:4096:8
export PYTHONPATH=checks
export HF_HUB_OFFLINE=1
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_prospective_double_arm_adrb2_v1/results
mkdir -p "$R" || exit 1
LOG=$R/pipeline.log
SCRIPT=checks/v11_methods/run_prospective_double_arm_adrb2.py
echo "=== pipeline start $(date) ===" >> "$LOG"
nvidia-smi --query-gpu=index,memory.used,memory.total,utilization.gpu --format=csv >> "$LOG" 2>&1
for stage_cmd in "checks/v11_methods/build_adrb2_derived_postfreeze.py" "$SCRIPT prepare"; do
  echo "=== stage $stage_cmd $(date) ===" >> "$LOG"
  $PY $stage_cmd >> "$LOG" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then echo "STAGE_FAILED $stage_cmd rc=$rc $(date)" >> "$LOG"; echo "PIPELINE_ABORT $stage_cmd" >> "$LOG"; exit 1; fi
done
ok=0
for i in $(seq 1 6); do
  echo "=== extract attempt $i $(date) ===" >> "$LOG"
  nvidia-smi --query-gpu=index,memory.used,memory.total,utilization.gpu --format=csv >> "$LOG" 2>&1
  nvidia-smi --query-compute-apps=pid,used_memory --format=csv >> "$LOG" 2>&1
  $PY $SCRIPT extract >> "$LOG" 2>&1
  rc=$?
  if [ $rc -eq 0 ]; then ok=1; echo "EXTRACT_DONE $(date)" >> "$LOG"; break; fi
  if [ $rc -eq 75 ]; then echo "OOM rc=75; sleep 120 then retry" >> "$LOG"; sleep 120; else echo "EXTRACT_FAILED rc=$rc $(date)" >> "$LOG"; break; fi
done
if [ $ok -ne 1 ]; then echo "PIPELINE_ABORT extract" >> "$LOG"; exit 1; fi
for stage in fit dev_audit replay deploy summarize; do
  echo "=== stage $stage $(date) ===" >> "$LOG"
  $PY $SCRIPT $stage >> "$LOG" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then echo "STAGE_FAILED $stage rc=$rc $(date)" >> "$LOG"; echo "PIPELINE_ABORT $stage" >> "$LOG"; exit 1; fi
  if [ $stage = dev_audit ] && [ -f "$R/rejection_summary.json" ]; then
    echo "CANDIDATE_REJECTED stop" >> "$LOG"; exit 0
  fi
done
echo "PIPELINE_DONE $(date)" >> "$LOG"