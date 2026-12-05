#!/bin/bash
# Prospective double-arm pipeline launcher: GPU extract with OOM wait-and-retry, then CPU stages.
cd /home/proxy-function-gap || exit 1
export CUBLAS_WORKSPACE_CONFIG=:4096:8
export PYTHONPATH=checks
export HF_HUB_OFFLINE=1
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_prospective_double_arm_v1/results
LOG=$R/pipeline.log
SCRIPT=checks/v11_methods/run_prospective_double_arm.py
echo "=== pipeline start $(date) ===" >> "$LOG"
ok=0
for i in $(seq 1 60); do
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