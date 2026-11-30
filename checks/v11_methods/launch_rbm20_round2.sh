#!/bin/bash
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rbm20_esm_v1
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
for attempt in 1 2 3 4 5 6 7 8; do
  while true; do
    FREE=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
    [ "$FREE" -ge 2500 ] && break
    echo "$(date -Is) r2 waiting GPU ${FREE}MiB" >> $R/results/round2_wait.log
    sleep 60
  done
  echo "$(date -Is) r2 attempt $attempt free=${FREE}MiB" >> $R/results/round2_wait.log
  cd /home/proxy-function-gap || exit 9
  CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=/home/proxy-function-gap/checks HF_HUB_OFFLINE=1 \
    "$PY" /home/proxy-function-gap/checks/v11_methods/verify_rbm20_round2.py > $R/results/round2.log 2>&1
  EC=$?
  echo "$(date -Is) r2 attempt $attempt exit=$EC" >> $R/results/round2_wait.log
  if [ $EC -eq 0 ]; then touch $R/results/round2_done.flag; exit 0; fi
  if grep -q "ROUND2 FAIL" $R/results/round2.log; then touch $R/results/round2_done.flag; exit 1; fi
  sleep 30
done
touch $R/results/round2_done.flag
exit 1
