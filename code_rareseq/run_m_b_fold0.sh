#!/bin/bash
# M-B SADE fold0 (trigger gate: M-A and M-LDAM both fail promotion gates).
# Experts: E1 BCE (linear probe), E1 kNN (instance-based), M-LDAM m0.5 (margin-trained).
# LoRA excluded: finetune runs save test predictions only, no val for label-free selection.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
B=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
E1=$B/e1_main_strict3train_p20_v2
OUT=$B/m_b_sade_v1/f0
cd "$W"
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
for f in "$E1/f0_modern_bce_s0/modern_val_predictions.tsv.gz" \
         "$E1/f0_modern_bce_s0/modern_test_predictions.tsv.gz" \
         "$E1/f0_knn/knn_val_predictions.tsv.gz" \
         "$E1/f0_knn/knn_test_predictions.tsv.gz" \
         "$B/m_ldam_v1/f0_m0.5_s0/modern_val_predictions.tsv.gz" \
         "$B/m_ldam_v1/f0_m0.5_s0/modern_test_predictions.tsv.gz"; do
  [ -f "$f" ] || { echo "MISSING $f"; exit 1; }
done
$PY m_b_sade.py --fold 0 --tracks neg1c,neg2 \
  --experts "bce=$E1/f0_modern_bce_s0/modern_{split}_predictions.tsv.gz" \
            "knn=$E1/f0_knn/knn_{split}_predictions.tsv.gz" \
            "ldam=$B/m_ldam_v1/f0_m0.5_s0/modern_{split}_predictions.tsv.gz" \
  --out "$OUT"
echo "M_B_FOLD0_DONE rc=$? $(date -Is)"