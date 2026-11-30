#!/bin/bash
cd /home/proxy-function-gap
export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks
P=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3/v3_1
for i in 1 2 3; do
  if $P checks/v11_methods/verify_rgs_v3_1_round2.py > $R/logs/round2.log 2>&1; then break; fi
  echo "round2 retry $i" >> $R/logs/round2.log
  sleep 10
done
echo DONE > $R/logs/round2_done.flag
