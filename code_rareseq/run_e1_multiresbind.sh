#!/usr/bin/env bash
set -eu
C=/home/ProxyFunctionGap
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
D="$R/e1_multiresbind_cross_cell_20261204"
PY=/root/miniconda3/envs/llr_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=/home/ProxyFunctionGap/pydeps:/root/rareseq/pydeps
cd "$C/code_rareseq"
region_order=${1:-rna}
case "$region_order" in
    rna) phases=(pilot full) ;;
    reference) phases=(pilot) ;;
    *) echo "Expected region order rna or reference" >&2; exit 2 ;;
esac
for phase in "${phases[@]}"; do
    pids=()
    for cell in HepG2 K562; do
        "$PY" -u e1_multiresbind.py --out "$D" --cell "$cell" --phase "$phase" --region-order "$region_order" \
            >> "$C/logs/multiresbind_${region_order}_${phase}_${cell}_20261204.log" 2>&1 &
        pids+=("$!")
    done
    failed=0
    for pid in "${pids[@]}"; do
        wait "$pid" || failed=1
    done
    if (( failed )); then
        echo "Source training failed in $phase; inspect the two cell-specific logs." >&2
        exit 1
    fi
    "$PY" -u e1_multiresbind_evaluate.py --root "$R" --phase "$phase" --region-order "$region_order"
done
