#!/bin/bash
# POST-HOC supplementary E5 AUROC-OOD bootstrap over all 72 pairs (3 seeds x 2 tracks x 12 RBPs).
# Does not upgrade the prespecified descriptive label. Spawn-safe script; thread caps set here.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
ROOT=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/e5/holdout_convergence
OUT=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/e5/ood_bootstrap_posthoc
cd "$W"
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for S in 0 1 2; do
  for T in neg1c neg2; do
    D="$ROOT/holdout_convergence_s${S}/${T}/scores"
    O="$OUT/s${S}_${T}"
    if [ -f "$O/e5_ood_bootstrap.tsv" ]; then echo "SKIP s${S}_${T}"; continue; fi
    [ -d "$D" ] || { echo "MISSING $D"; exit 1; }
    echo "START s${S}_${T} $(date -Is)"
    $PY e5_ood_bootstrap.py --scores-dir "$D" --out "$O" --n-boot 2000 --jobs 8
    echo "END s${S}_${T} rc=$? $(date -Is)"
  done
done
echo "E5_OOD_BOOT_ALL_DONE $(date -Is)"