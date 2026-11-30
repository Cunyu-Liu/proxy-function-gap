#!/bin/bash
cd /home/proxy-function-gap
export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks
P=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3
for name in defined_tcell_r1 defined_tcell_r2 defined_hepg2_r1 ogden n50_hek293t_r1 cao_pc3 gse349290 gse304851_gck scenario_gb1 scenario_gfp scenario_aav9 cao_pc3_upgrade gba1_esm rad51d_esm; do
  for i in 1 2 3; do
    if $P checks/v11_methods/run_rgs_v3.py test --name $name >> $R/logs/test_$name.log 2>&1; then break; fi
    echo "retry $i for $name" >> $R/logs/test_$name.log
    sleep 10
  done
done
$P checks/v11_methods/run_rgs_v3.py summarize > $R/logs/summarize.log 2>&1
echo DONE > $R/logs/test_done.flag
