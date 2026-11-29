#!/bin/bash
# M-LDAM candidate 1 (decision doc 2026-11-29): frequency-aware within-class margin,
# independent frozen heads, fold0 seed0, both tracks. Grid max_margin {0.5,1,2},
# selection by tail mean val AUPRC (neg1c+neg2 pooled per track), test of selected config only.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_ldam_v1
LOGDIR=/home/ProxyFunctionGap/logs/m_ldam
mkdir -p "$LOGDIR"
cd "$W"
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
for M in 0.5 1.0 2.0; do
  TAG=f0_m${M}_s0
  OUT=$BASE/$TAG
  if [ -f "$OUT/modern_results.tsv" ]; then
    echo "SKIP $TAG (done)"
  else
    echo "START $TAG $(date -Is)"
    $PY e1_frozen_baselines.py modern \
      --windows-dir /root/rareseq/data/e0/windows \
      --neg-dir /root/rareseq/data/e0/neg \
      --emb-dir /root/rareseq/data/e0/emb \
      --positives-audit /root/rareseq/data/e0/positives_audit.tsv \
      --split-clstr /root/rareseq/data/e0/splits/clusters.id90.clstr \
      --exps-file /root/rareseq/data/e0/main_exps.txt \
      --loss ldam --max-margin $M --folds 0 --tracks neg1c,neg2 --seed 0 \
      --log /home/ProxyFunctionGap/logs/experiments.jsonl \
      --data-version e0-v2-id90-strict3train-main \
      --out "$OUT" > "$LOGDIR/$TAG.log" 2>&1
    echo "END $TAG rc=$? $(date -Is)"
  fi
done
$PY - <<'EOF' | tee "$LOGDIR/selection.txt"
import pandas as pd, glob, os
base = "/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_ldam_v1"
best, bestval = None, -1
for out in sorted(glob.glob(base + "/f0_m*_s0")):
    f = os.path.join(out, "modern_results.tsv")
    if not os.path.exists(f):
        print("MISSING", out); continue
    df = pd.read_csv(f, sep="\t")
    va = df[(df.split == "val") & (df.tier == "tail")]
    v = float(va.auprc.mean())
    print("VAL", os.path.basename(out), v)
    if v > bestval:
        bestval, best = v, out
print("BEST_CONFIG", best, "val_tail_auprc=", bestval)
if best:
    df = pd.read_csv(os.path.join(best, "modern_results.tsv"), sep="\t")
    te = df[df.split == "test"]
    print(te.groupby(["track", "tier"])[["auroc", "auprc"]].mean().round(6).to_string())
EOF
echo "M_LDAM_SELECT_DONE $(date -Is)"