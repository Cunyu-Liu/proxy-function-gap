#!/bin/bash
# M-A post-verdict extension: selected config -> neg1c seeds 1,2 + neg2 seed0 (fold0).
# Run only after the selected config passes the fold0 seed0 test verdict gate.
# No re-selection on neg2: config transfers as-is (honest cross-track test).
set -uo pipefail
PY=/root/miniconda3/envs/llr_env/bin/python
W=/home/ProxyFunctionGap/code_rareseq
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_a_functional_calibration_v1
SEL=/home/ProxyFunctionGap/logs/m_a_select/selection.txt
LOGDIR=/home/ProxyFunctionGap/logs/m_a_extend
mkdir -p "$LOGDIR"
cd "$W"
export PYTHONPATH=/root/rareseq/pydeps:/root/rnaft/pypath
TAG=$(grep BEST_CONFIG "$SEL" | awk '{print $2}')
[ -n "$TAG" ] || { echo "NO_BEST_CONFIG"; exit 1; }
R=$(echo "$TAG" | sed -E 's/.*_r([0-9]+)_sh.*/\1/')
SH=$(echo "$TAG" | sed -E 's/.*_sh([0-9.]+)_s0.*/\1/')
echo "EXTEND config r=$R shrink=$SH from $TAG"
run(){ local TRK=$1 S=$2
  local OUT=$BASE/f0_${TRK}_r${R}_sh${SH}_s${S}
  if [ -f "$OUT/test_metrics.tsv" ]; then echo "SKIP $OUT (done)"; return; fi
  $PY m_a_residual.py --fold 0 --tracks "$TRK" --rank "$R" --shrink "$SH" --seed "$S" \
    --min-delta 0.001 --out "$OUT" > "$LOGDIR/f0_${TRK}_r${R}_sh${SH}_s${S}.log" 2>&1
  echo "END f0_${TRK}_r${R}_sh${SH}_s${S} rc=$? $(date -Is)"
}
run neg1c 1 &
run neg1c 2 &
run neg2 0 &
wait
echo "M_A_EXTEND_DONE $(date -Is)"