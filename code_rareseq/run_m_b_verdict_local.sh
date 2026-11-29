#!/bin/bash
# Local M-B verdict pipeline: fetch SADE aggregation outputs, filter to the val-selected
# method, then method_verdict (vs E1 3-seed aggregate) + seed-matched bootstrap (vs E1 s0).
# Usage: SSHPASS='<cluster password>' bash run_m_b_verdict_local.sh [seed]
set -uo pipefail
S=${1:-0}
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/m_b_sade_v1/f0_s${S}
D=figures/data_20261128/m_b_f0_s${S}
if [ "$S" = 0 ]; then BCE_REF=figures/data_20261128/e1_f0_pertask/modern_results.tsv; else BCE_REF=figures/data_20261128/e1_f0_pertask/modern_results_s${S}.tsv; fi
mkdir -p "$D"
sshpass -e ssh -p 29375 -o StrictHostKeyChecking=no -o ConnectTimeout=30 root@px2-jcy.matpool.com \
  "tar czf - -C $BASE agg_metrics.tsv selection.json selected_test_summary.tsv | base64" > /tmp/m_b_f0.b64 || { echo FETCH_FAILED; exit 1; }
python3 - "$D" <<'EOF'
import base64, tarfile, io, sys, json
import pandas as pd
d = sys.argv[1]
data = base64.b64decode("".join(open("/tmp/m_b_f0.b64").read().split()))
tarfile.open(fileobj=io.BytesIO(data), mode="r:gz").extractall(d)
sel = json.load(open(f"{d}/selection.json"))["selected_method"]
df = pd.read_csv(f"{d}/agg_metrics.tsv", sep="\t")
df = df[(df.method == sel) & (df.split == "test")]
df.to_csv(f"{d}/test_metrics.tsv", sep="\t", index=False)
print("SELECTED", sel, "test rows", len(df))
EOF
python3 code_rareseq/method_verdict.py --method "$D/test_metrics.tsv" \
  --e1 figures/data_20261128/e1_cv_by_fold.tsv --fold 0 --out "$D/verdict.tsv" || exit 1
python3 code_rareseq/bootstrap_method.py --method "$D/test_metrics.tsv" \
  --bce "$BCE_REF" \
  --knn figures/data_20261128/e1_f0_pertask/knn_results.tsv \
  --extra-baseline figures/data_20261128/m_ldam_m05/modern_results.tsv \
  --fold 0 --out "$D/bootstrap.tsv" || exit 1
echo "M_B_LOCAL_VERDICT_DONE seed=$S (gate reference = strongest single expert max(BCE_s$S,kNN,LDAM); E5 conflict-reduction component separate)"