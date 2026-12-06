#!/usr/bin/env bash
# SUV3 SUPV3L1 Multi-resBind optional arm (pre-registration section 7.3, gate G6).
# Usage: run_suv3_multiresbind.sh [atlas|data|score|all]
#   atlas: build + independently verify the retained-pair atlas (CPU, no scoring).
#   data:  region-fold assignment for SUPV3L1 only, then the G6 gate (CPU).
#   score: pilot + full external scoring; refuses to run unless G6 passed (GPU).
#   all (default): atlas -> data -> G6 -> score only if feasible.
# Subset runs read/write suffixed receipts (inputs_supv3l1.json, *_supv3l1.*);
# the legacy SSB/TROVE2 receipts and per-assay outputs are never rewritten.
# G6: any empty fold (zero assigned or zero retained pairs) or retained < 200
#     -> arm recorded "infeasible/not run"; main endpoints unaffected.
set -euo pipefail
C=/home/ProxyFunctionGap
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
E=/root/rareseq/data/e0
W=$R/e5/suv3_gse301408
O=$R/e5/external_multiresbind_20261204
PY=/root/miniconda3/envs/llr_env/bin/python
export PYTHONPATH=$C/code_rareseq:$W/code:/root/rareseq/pydeps
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
LOG=$C/logs/suv3_experiments.jsonl
DLOG=$C/logs/suv3_multiresbind_data_20261206.log
MODE=${1:-all}
case "$MODE" in atlas|data|score|all) ;; *) echo "mode must be atlas|data|score|all"; exit 2 ;; esac
mkdir -p "$C/logs"
cd "$C/code_rareseq"

# logged <kind> <config-json> <receipt-path-or-empty> <cmd...>
logged () {
  local kind=$1 config=$2 receipt=$3; shift 3
  "$PY" - "$kind" "$config" "$receipt" "$LOG" "$@" <<'PY'
import json, subprocess, sys
from pathlib import Path
from log_run import RunLogger
kind, config, receipt, log, *cmd = sys.argv[1:]
lg = RunLogger(log, stage="E5", kind=kind)
lg.start(config=json.loads(config), seed=20261204, data_version="suv3-gse301408-20261206",
         code_version="e5-multiresbind-supv3l1-arm-20261206")
proc = subprocess.run(cmd)
metrics = {"exit_code": proc.returncode}
if receipt and Path(receipt).exists():
    metrics["receipt"] = json.loads(Path(receipt).read_text())
lg.finish(metrics=metrics, outputs=[receipt] if receipt else [],
          notes=" ".join(cmd), status="completed" if proc.returncode == 0 else "failed")
sys.exit(proc.returncode)
PY
}

g6_receipt () {  # $1 = passed|infeasible, $2 = reason, $3 = empty-fold list json
  "$PY" - "$O" "$1" "$2" "$3" <<'PY'
import json, sys
from pathlib import Path
import pandas as pd
out, status, reason, empty = Path(sys.argv[1]), sys.argv[2], sys.argv[3], json.loads(sys.argv[4])
rep, cov = None, []
ip = out / "inputs_supv3l1.json"
if ip.exists():
    rep = [s for s in json.loads(ip.read_text())["assays"] if s["rbp"] == "SUPV3L1"][0]
cp = out / "fold_coverage_supv3l1.tsv"
if cp.exists():
    cov = json.loads(pd.read_csv(cp, sep="\t").to_json(orient="records"))
gate = dict(
    status=status,
    rule="G6: any empty fold (zero assigned or retained) or retained pairs < 200 -> infeasible/not run",
    min_retained=200,
    reason=reason,
    retained=rep["retained"] if rep else None,
    retained_genes=rep["retained_genes"] if rep else None,
    empty_folds=empty,
    per_fold=cov,
    losses=rep["losses"] if rep else None,
    scoring="run" if status == "passed" else "not run (optional arm; main endpoints unaffected)",
)
(out / "g6_supv3l1.json").write_text(json.dumps(gate, indent=2) + "\n")
print(json.dumps(gate), flush=True)
PY
  logged suv3_multiresbind_g6 '{"gate":"G6 feasibility","rbps":["SUPV3L1"]}' \
    "$O/g6_supv3l1.json" true
}

if [ "$MODE" = atlas ] || [ "$MODE" = all ]; then
  echo "SUV3_MULTIRESBIND_ATLAS $(date -Is)"
  logged suv3_multiresbind_atlas \
    '{"experiment":"SUV3_Ngn2_ecCLIP","gate":"primary neg1c leakage-retained","rbps":["SUPV3L1"]}' \
    "$W/multiresbind_ngn2/verification.json" \
    "$PY" suv3_multiresbind_atlas.py --panel "$W/panel" --leakage "$W/leakage" \
      --emb-root "$W" --downloads "$W/downloads" \
      --genome /root/rareseq/data/ref/genome/hg38.fa --out "$W/multiresbind_ngn2"
fi

if [ "$MODE" = data ] || [ "$MODE" = all ]; then
  echo "SUV3_MULTIRESBIND_DATA $(date -Is)"
  rc=0
  logged suv3_multiresbind_external_inputs \
    '{"rbps":["SUPV3L1"],"assignment":"e5_multiresbind_external_data unchanged rules"}' \
    "$O/inputs_supv3l1.json" \
    "$PY" e5_multiresbind_external_data.py --root "$R" --e0 "$E" \
      --genome /root/rareseq/data/ref/genome/hg38.fa --rbps SUPV3L1 > "$DLOG" 2>&1 || rc=$?
  cat "$DLOG"
  if [ "$rc" -ne 0 ]; then
    if grep -q "Empty assigned external fold" "$DLOG"; then
      FOLD=$(grep -o "Empty assigned external fold: SUPV3L1 [0-9]*" "$DLOG" | awk '{print $NF}' | head -1)
      echo "SUV3_MULTIRESBIND_G6 $(date -Is)"
      g6_receipt infeasible "builder raised on empty assigned fold $FOLD" "[$FOLD]"
      echo "SUV3_MULTIRESBIND_G6_INFEASIBLE $(date -Is)"
      exit 0
    fi
    exit "$rc"
  fi
  echo "SUV3_MULTIRESBIND_G6 $(date -Is)"
  rc=0
  "$PY" - "$O" <<'PY' || rc=$?
import json, sys
from pathlib import Path
import pandas as pd
out = Path(sys.argv[1])
rep = [s for s in json.loads((out / "inputs_supv3l1.json").read_text())["assays"] if s["rbp"] == "SUPV3L1"]
assert len(rep) == 1
rep = rep[0]
cov = pd.read_csv(out / "fold_coverage_supv3l1.tsv", sep="\t")
assert len(cov) == 5 and sorted(cov.fold.tolist()) == [0, 1, 2, 3, 4]
empty = cov[(cov.assigned == 0) | (cov.retained == 0)].fold.tolist()
if empty:
    print("G6_EMPTY_FOLDS " + json.dumps(empty), flush=True)
    sys.exit(3)
if rep["retained"] < 200:
    print("G6_RETAINED_BELOW_200 " + str(rep["retained"]), flush=True)
    sys.exit(3)
print("G6_COUNTS_OK retained=" + str(rep["retained"]), flush=True)
PY
  if [ "$rc" -eq 0 ]; then
    g6_receipt passed "five non-empty folds and retained >= 200" "[]"
  elif [ "$rc" -eq 3 ]; then
    EMPTY=$("$PY" -c "
import json, pandas as pd
cov = pd.read_csv('$O/fold_coverage_supv3l1.tsv', sep='\t')
print(json.dumps(cov[(cov.assigned == 0) | (cov.retained == 0)].fold.tolist()))")
    g6_receipt infeasible "empty fold or retained < 200 (see per_fold/retained)" "$EMPTY"
    echo "SUV3_MULTIRESBIND_G6_INFEASIBLE $(date -Is)"
    exit 0
  else
    exit "$rc"
  fi
fi

if [ "$MODE" = score ] || [ "$MODE" = all ]; then
  if [ ! -s "$O/g6_supv3l1.json" ]; then echo "G6 receipt missing; run data mode first"; exit 2; fi
  G6=$("$PY" -c "import json;print(json.load(open('$O/g6_supv3l1.json'))['status'])")
  if [ "$G6" != passed ]; then
    echo "SUV3_MULTIRESBIND_G6_INFEASIBLE score skipped $(date -Is)"
    exit 0
  fi
  while [ "$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)" -lt 4000 ]; do sleep 45; done
  for PHASE in pilot full; do
    echo "SUV3_MULTIRESBIND_SCORE $PHASE $(date -Is)"
    logged "suv3_multiresbind_external_$PHASE" \
      "{\"rbps\":[\"SUPV3L1\"],\"phase\":\"$PHASE\"}" \
      "$O/${PHASE}_supv3l1.json" \
      "$PY" e5_multiresbind_external.py --root "$R" --phase "$PHASE" --rbps SUPV3L1
  done
fi
echo "SUV3_MULTIRESBIND_${MODE^^}_DONE $(date -Is)"
