#!/bin/bash
# M-A post-selection verdict: evaluate the selected best config's saved best.pt on isolated test.
# Run after run_m_a_select.sh writes selection.txt (BEST_CONFIG). No retraining.
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_a_functional_calibration_v1
SEL=/home/ProxyFunctionGap/logs/m_a_select/selection.txt
cd "$W"
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
TAG=$(grep BEST_CONFIG "$SEL" | awk '{print $2}')
if [ -z "$TAG" ]; then echo "NO_BEST_CONFIG yet"; exit 1; fi
CKPT="$BASE/$TAG/best.pt"
OUT="$BASE/$TAG/test_eval"
echo "SELECTED $TAG ckpt=$CKPT"
$PY m_a_eval_test.py --ckpt "$CKPT" --fold 0 --tracks neg1c,neg2 --out "$OUT"
$PY m_a_eval_test.py --ckpt "$CKPT" --fold 0 --tracks neg1c,neg2 --shuffle-rbp --out "${OUT}_perm"
echo "M_A_VERDICT_EVAL_DONE $TAG $(date -Is)"