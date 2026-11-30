#!/bin/bash
# Independent round-2/3 verification wrapper (GPU contention retry for AAV/Cao).
cd /home/proxy-function-gap || exit 1
export CUBLAS_WORKSPACE_CONFIG=:4096:8
export PYTHONPATH=checks
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
S=checks/v11_methods/verify_rgs_multisurface_v2.py
for n in gse304851_gck scenario_gb1 scenario_gfp; do
  $PY $S round2 --name "$n" || exit 1
done
for n in scenario_aav9 cao_pc3_upgrade; do
  ok=0
  for t in $(seq 1 60); do
    if $PY $S round2 --name "$n"; then ok=1; break; fi
    echo "[verify-wrapper] round2 $n attempt $t failed ($(date)); sleep 60"
    sleep 60
  done
  [ $ok -eq 1 ] || { echo "[verify-wrapper] round2 $n never succeeded"; exit 1; }
done
$PY $S round3 || exit 1
echo "[verify-wrapper] ROUND23_DONE"