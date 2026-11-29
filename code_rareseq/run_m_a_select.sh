#!/bin/bash
# M-A rank/shrink validation-only selection (fold0 seed0 neg1c). Picks best val_tail_auprc.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_a_functional_calibration_v1
LOGDIR=/home/ProxyFunctionGap/logs/m_a_select
mkdir -p "$LOGDIR"
cd "$W"
BEST=""; BESTVAL=-1
for R in 4 8 16; do
  for SH in 0.1 1.0 10.0; do
    TAG=f0_neg1c_r${R}_sh${SH}_s0
    OUT=$BASE/$TAG
    if [ -f "$OUT/train_metrics.json" ]; then
      echo "SKIP $TAG (done)"
    else
      echo "START $TAG $(date -Is)"
      $PY m_a_residual.py --fold 0 --tracks neg1c --rank $R --shrink $SH --seed 0 --skip-test --min-delta 0.001 --out "$OUT" > "$LOGDIR/$TAG.log" 2>&1
      echo "END $TAG rc=$? $(date -Is)"
    fi
    VAL=$($PY -c "import json;print(json.load(open('$OUT/train_metrics.json'))['val_tail_auprc'])" 2>/dev/null || echo -1)
    echo "VAL $TAG $VAL"
    CMP=$($PY -c "print(1 if $VAL>$BESTVAL else 0)")
    if [ "$CMP" = 1 ]; then BESTVAL=$VAL; BEST=$TAG; fi
  done
done
echo "BEST_CONFIG $BEST val_tail_auprc=$BESTVAL" | tee "$LOGDIR/selection.txt"