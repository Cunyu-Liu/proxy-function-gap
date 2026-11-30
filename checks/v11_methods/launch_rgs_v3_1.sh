#!/bin/bash
cd /home/proxy-function-gap
export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks
P=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3/v3_1
for i in 1 2 3; do
  if $P checks/v11_methods/run_rgs_v3_1.py all > $R/logs/run_all.log 2>&1; then break; fi
  echo "retry $i" >> $R/logs/run_all.log
  sleep 10
done
echo DONE > $R/logs/run_done.flag
