#!/bin/bash
cd /home/proxy-function-gap
export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks
P=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3
while kill -0 228010 2>/dev/null; do sleep 20; done
if [ -f "$R/logs/round2_done.flag" ]; then exit 0; fi
for i in 1 2 3 4 5; do
  if $P checks/v11_methods/verify_rgs_v3_round2.py > $R/logs/round2_guard_$i.log 2>&1; then
    cp $R/logs/round2_guard_$i.log $R/logs/round2.log
    echo DONE > $R/logs/round2_done.flag
    exit 0
  fi
  sleep 15
done
