#!/usr/bin/env bash
set -euo pipefail

C=/home/ProxyFunctionGap
E=/root/rareseq/data/e0
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
D="$R/e1_tail_pysster101_20261204"
X="$R/e1_tail_same_library_20261204/tail_experiments.txt"
PY=/root/miniconda3/envs/llr_env/bin/python
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$C/code_rareseq"

fit_phase() {
    local label=$1 folds=$2 seeds=$3 t pid failed=0
    local -a jobs=()
    for t in neg1c neg2; do
        "$PY" -u e1_pysster101.py --windows-dir "$E/windows" --neg-dir "$E/neg" \
            --positives-audit "$E/positives_audit.tsv" --exps-file "$X" --out "$D" \
            --external "$R/e5/ecclip_panel/ssb_matched" --tracks "$t" --folds "$folds" --seeds "$seeds" \
            > "$C/logs/pysster101_${label}_$t.log" 2>&1 &
        jobs+=("$!")
    done
    for pid in "${jobs[@]}"; do wait "$pid" || failed=1; done
    return "$failed"
}

verify_phase() {
    "$PY" -u e1_pysster_verify.py --root "$R" --e0 "$E" --exps "$X" \
        --folds "$1" --seeds "$2" --out "$D/$3"
}

case "$1" in
    screen)
        test -s "$D/pilot_acceptance/verification.json"
        fit_phase screen 0 0
        verify_phase 0 0 fold0_seed0
        ;;
    full)
        test -s "$D/fold0_seed0/verification.json"
        fit_phase full 0,1,2,3,4 0,1,2
        verify_phase 0,1,2,3,4 0,1,2 five_fold_three_seed
        ;;
    *) echo "Use screen or full" >&2; exit 2 ;;
esac
