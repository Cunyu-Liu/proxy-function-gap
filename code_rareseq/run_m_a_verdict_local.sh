#!/bin/bash
# Local M-A verdict pipeline: fetch the watcher's test eval for the selected config,
# then run method_verdict (vs E1 3-seed aggregate) and seed-matched bootstrap (vs E1 s0).
# Usage: SSHPASS='<cluster password>' bash run_m_a_verdict_local.sh <best_tag>
# Requires: sshpass, python3 with numpy/pandas/scipy. Password never stored in this file.
set -uo pipefail
TAG=${1:?usage: SSHPASS=... bash run_m_a_verdict_local.sh <best_tag>}
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_a_functional_calibration_v1
D=figures/data_20261128/m_a_selected
mkdir -p "$D"
sshpass -e ssh -p 29375 -o StrictHostKeyChecking=no -o ConnectTimeout=30 root@px2-jcy.matpool.com \
  "tar czf - -C $BASE/$TAG test_eval/test_metrics.tsv test_eval/test_summary.tsv test_eval/eval_meta.json test_eval_perm/test_metrics.tsv test_eval_perm/eval_meta.json | base64" > /tmp/m_a_sel.b64 || { echo FETCH_FAILED; exit 1; }
python3 - "$D" <<'EOF'
import base64, tarfile, io, sys, os
d = sys.argv[1]
data = base64.b64decode("".join(open("/tmp/m_a_sel.b64").read().split()))
tf = tarfile.open(fileobj=io.BytesIO(data), mode="r:gz")
for m in tf.getmembers():
    m.name = m.name.replace("test_eval_perm/", "perm_").replace("test_eval/", "")
    tf.extract(m, d)
print("FETCHED", d)
EOF
python3 code_rareseq/method_verdict.py --method "$D/test_metrics.tsv" \
  --e1 figures/data_20261128/e1_cv_by_fold.tsv --fold 0 --out "$D/verdict.tsv" || exit 1
python3 code_rareseq/method_verdict.py --method "$D/perm_test_metrics.tsv" \
  --e1 figures/data_20261128/e1_cv_by_fold.tsv --fold 0 --out "$D/verdict_perm.tsv" || exit 1
python3 code_rareseq/bootstrap_method.py --method "$D/test_metrics.tsv" \
  --bce figures/data_20261128/e1_f0_pertask/modern_results.tsv \
  --knn figures/data_20261128/e1_f0_pertask/knn_results.tsv --fold 0 --out "$D/bootstrap.tsv" || exit 1
echo "=== S2 gate tail comparison (main vs identity-shuffled) ==="
python3 - "$D" <<'EOF'
import pandas as pd, sys
d = sys.argv[1]
a = pd.read_csv(f"{d}/verdict.tsv", sep="\t"); b = pd.read_csv(f"{d}/verdict_perm.tsv", sep="\t")
t = a[a.tier == "tail"].merge(b, on=["track", "tier"], suffixes=("", "_perm"))
print(t[["track", "d_auroc_vs_bce", "d_auprc_vs_bce", "d_auroc_vs_bce_perm", "d_auprc_vs_bce_perm"]].round(5).to_string(index=False))
EOF
echo "M_A_LOCAL_VERDICT_DONE $TAG"