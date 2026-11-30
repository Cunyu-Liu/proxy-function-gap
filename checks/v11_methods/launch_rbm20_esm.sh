#!/bin/bash
# Wait for shared GPU to free >=6GB, then run the frozen RBM20 ESM protocol; retry on failure.
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rbm20_esm_v1
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
SCRIPT=/home/proxy-function-gap/checks/v11_methods/run_rbm20_esm.py
WAITLOG=$R/results/gpu_wait.log
mkdir -p "$R/results"
wait_gpu() {
  while true; do
    FREE=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
    if [ "$FREE" -ge 6000 ]; then echo "$(date -Is) GPU free ${FREE}MiB -> go" >> "$WAITLOG"; return 0; fi
    echo "$(date -Is) waiting GPU: ${FREE}MiB free" >> "$WAITLOG"
    sleep 60
  done
}
for attempt in 1 2 3 4 5; do
  wait_gpu
  echo "$(date -Is) attempt $attempt launching" >> "$WAITLOG"
  cd /home/proxy-function-gap || exit 9
  CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=/home/proxy-function-gap/checks HF_HUB_OFFLINE=1 \
    "$PY" "$SCRIPT" > "$R/results/run.log" 2>&1
  EC=$?
  echo "$(date -Is) attempt $attempt exit=$EC" >> "$WAITLOG"
  if [ $EC -eq 0 ] && grep -q RBM20_RUN_COMPLETE "$R/results/run.log"; then
    echo "$(date -Is) SUCCESS" >> "$WAITLOG"
    touch "$R/results/run_done.flag"
    exit 0
  fi
  sleep 30
done
echo "$(date -Is) FAILED after 5 attempts" >> "$WAITLOG"
touch "$R/results/run_done.flag"
exit 1
