#!/bin/bash
# wait for shared GPU memory then run full regression (process script, ctc_v2_extended task)
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_ctc_v2_extended
for i in $(seq 1 90); do
  free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits | head -1)
  if [ "$free" -ge 12000 ]; then
    echo "GPU free ${free}MiB at attempt $i; running pytest" >> $R/verification/pytest_retry.log
    cd /home/proxy-function-gap
    CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks /root/miniconda3/envs/lucaone_cu128/bin/python -m pytest -q >> $R/verification/pytest_retry.log 2>&1
    echo "PYTEST_RETRY_EXIT=$?" >> $R/verification/pytest_retry.log
    exit 0
  fi
  sleep 60
done
echo "GPU never freed within 90 min" >> $R/verification/pytest_retry.log
