#!/bin/bash
cd /home/proxy-function-gap
export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks
P=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3
for i in $(seq 1 300); do
  if [ -f "$R/results/frames/gse349290.npz" ]; then break; fi
  if $P checks/v11_methods/run_rgs_v3.py frames --only gse349290 >> $R/logs/frames.log 2>&1; then
    echo "gse349290 frames OK on attempt $i" >> $R/logs/frames.log
    break
  fi
  echo "gse349290 GPU busy, retry $i $(date +%H:%M:%S)" >> $R/logs/frames.log
  sleep 30
done
if [ ! -f "$R/results/frames/gse349290.npz" ]; then
  echo "GAVE UP waiting for GPU" >> $R/logs/frames.log
  exit 1
fi
$P checks/v11_methods/run_rgs_v3.py gates > $R/logs/gates.log 2>&1 || exit 1
echo DONE > $R/logs/frames_gates_done.flag
