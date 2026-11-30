#!/bin/bash
# RGS multisurface v2 pipeline wrapper: process-level retry for GPU contention.
cd /home/proxy-function-gap || exit 1
export CUBLAS_WORKSPACE_CONFIG=:4096:8
export PYTHONPATH=checks
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
S=checks/v11_methods/run_rgs_multisurface_v2.py
$PY $S audit || exit 1
ok=0
for t in $(seq 1 80); do
  if $PY $S gates; then ok=1; break; fi
  echo "[wrapper] gates attempt $t failed ($(date)); sleep 60"
  sleep 60
done
[ $ok -eq 1 ] || { echo "[wrapper] gates never succeeded"; exit 1; }
for name in gse304851_gck scenario_gb1 scenario_gfp scenario_aav9 cao_pc3_upgrade; do
  $PY $S test --name "$name" || exit 1
done
$PY $S summarize || exit 1
echo "[wrapper] ALL_DONE"