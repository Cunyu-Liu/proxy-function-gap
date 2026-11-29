#!/bin/bash
# M-B SADE three-seed fold0 (prereg amendment 2): seed axis = BCE expert seeds 0/1/2;
# kNN deterministic, LDAM m0.5 seed0 fixed across seeds. Trigger gate: M-A and M-LDAM
# both fail promotion gates. Per-seed val selection of A0/A1/A2; test isolated.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
B=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
E1=$B/e1_main_strict3train_p20_v2
LDAM=$B/m_ldam_v1/f0_m0.5_s0
cd "$W"
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
for S in 0 1 2; do
  for f in "$E1/f0_modern_bce_s${S}/modern_val_predictions.tsv.gz" \
           "$E1/f0_modern_bce_s${S}/modern_test_predictions.tsv.gz"; do
    [ -f "$f" ] || { echo "MISSING $f"; exit 1; }
  done
done
for f in "$E1/f0_knn/knn_val_predictions.tsv.gz" "$E1/f0_knn/knn_test_predictions.tsv.gz" \
         "$LDAM/modern_val_predictions.tsv.gz" "$LDAM/modern_test_predictions.tsv.gz"; do
  [ -f "$f" ] || { echo "MISSING $f"; exit 1; }
done
for S in 0 1 2; do
  OUT=$B/m_b_sade_v1/f0_s${S}
  if [ -f "$OUT/selection.json" ]; then echo "SKIP s$S (done)"; continue; fi
  echo "START M_B s$S $(date -Is)"
  $PY m_b_sade.py --fold 0 --tracks neg1c,neg2 \
    --experts "bce=$E1/f0_modern_bce_s${S}/modern_{split}_predictions.tsv.gz" \
              "knn=$E1/f0_knn/knn_{split}_predictions.tsv.gz" \
              "ldam=$LDAM/modern_{split}_predictions.tsv.gz" \
    --out "$OUT" > /home/ProxyFunctionGap/logs/m_b_sade_f0_s${S}.log 2>&1
  echo "END M_B s$S rc=$? $(date -Is)"
done
echo "M_B_THREE_SEED_DONE $(date -Is)"