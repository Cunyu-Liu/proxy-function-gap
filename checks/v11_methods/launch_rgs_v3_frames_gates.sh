#!/bin/bash
cd /home/proxy-function-gap
export CUBLAS_WORKSPACE_CONFIG=:4096:8 PYTHONPATH=checks
P=/root/miniconda3/envs/lucaone_cu128/bin/python
R=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3
CPU_SURFACES="defined_tcell_r1 defined_tcell_r2 defined_hepg2_r1 ogden n50_hek293t_r1 cao_pc3 gse304851_gck scenario_gb1 scenario_gfp scenario_aav9 cao_pc3_upgrade gba1_esm rad51d_esm"
$P checks/v11_methods/run_rgs_v3.py frames --only $CPU_SURFACES >> $R/logs/frames.log 2>&1 || exit 1
for i in $(seq 1 60); do
  if $P checks/v11_methods/run_rgs_v3.py frames --only gse349290 >> $R/logs/frames.log 2>&1; then
    echo "gse349290 frames OK on attempt $i" >> $R/logs/frames.log
    break
  fi
  echo "gse349290 GPU busy, retry $i" >> $R/logs/frames.log
  sleep 20
done
$P checks/v11_methods/run_rgs_v3.py gates > $R/logs/gates.log 2>&1
echo DONE > $R/logs/frames_gates_done.flag
