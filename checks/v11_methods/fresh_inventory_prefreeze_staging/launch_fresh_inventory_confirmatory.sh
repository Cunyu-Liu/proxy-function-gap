#!/bin/bash
# FGFR2/MET fresh-inventory DAS-v1 Tier-2b confirmatory launcher (TEMPLATE).
# GPU scoring authorized 2026-12-06. Identity/split/hash + protocol are frozen
# before any label access; shared GPU occupancy is logged and OOM retries are bounded.
#
# Order: postfreeze derived build (FIRST label access, guarded one-shot) ->
# prepare -> GPU extract (OOM wait-and-retry, occupancy logged per attempt) ->
# CPU stages fit / dev_audit / replay / deploy / summarize.
# dev_audit rejection stops the pipeline before any test evaluation.
#
# Future work (implement at GPU authorization, read-only reuse of the ADRB2 /
# prospective_double_arm framework; do NOT modify existing tracked files):
#   checks/v11_methods/build_fresh_inventory_derived_postfreeze.py
#   checks/v11_methods/run_das_v1_tier2b_fresh.py
# Both mirror build_adrb2_derived_postfreeze.py / run_prospective_double_arm_adrb2.py
# and read the frozen prefreeze manifests below as hash-asserted inputs.
set -u
cd /home/proxy-function-gap || exit 1
export CUBLAS_WORKSPACE_CONFIG=:4096:8
export PYTHONPATH=checks
export HF_HUB_OFFLINE=1
PY=/root/miniconda3/envs/lucaone_cu128/bin/python
ROOT=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_das_v1_tier2b_fresh_inventory_v1
R=$ROOT/results
COMMITTED=checks/v11_methods/fresh_inventory_prefreeze_staging
PREFREEZE=$ROOT/prefreeze/manifests/fresh_inventory_prefreeze_frozen.json
mkdir -p "$R" "$ROOT/protocol" "$ROOT/prefreeze/manifests" "$ROOT/raw" "$ROOT/derived" || exit 1
LOG=$R/pipeline.log
SCRIPT=checks/v11_methods/run_das_v1_tier2b_fresh.py
SURFACE="${1:-met_estevam2023}"   # met_estevam2023 (rank1) | fgfr2_erdafitinib (rank2)

# Setup: copy committed protocol artifacts to the run root (idempotent).
# PREREQUISITE at GPU authorization: mirror the prefreeze raw/ files (label-bearing
# CSVs + reference fastas + MaveDB metadata + ProteinGym reference CSV) into $ROOT/raw
# and verify each against $ROOT/prefreeze/manifests/hash_manifest.json. Raw data is
# NOT committed (DATA_AVAILABILITY discipline); it is re-downloaded from official
# sources by the prefreeze builders / data_download scripts at authorization.
cp "$COMMITTED/manifests/fresh_inventory_confirmatory_protocol.json" "$ROOT/protocol/" || exit 1
$PY -c "import hashlib,pathlib; p=pathlib.Path('$ROOT/protocol/fresh_inventory_confirmatory_protocol.json'); pathlib.Path('$ROOT/protocol/protocol_sha256.txt').write_text(hashlib.sha256(p.read_bytes()).hexdigest()+'\n')"
cp "$COMMITTED"/manifests/*.json "$ROOT/prefreeze/manifests/" || exit 1
# Identity TSVs and raw label-bearing files live only under /teams (not GitHub).

echo "=== pipeline start $(date) surface=$SURFACE ===" >> "$LOG"
# 0) assert prefreeze freeze hash BEFORE any label access
$PY - "$PREFREEZE" >> "$LOG" 2>&1 <<'PYEOF' || { echo "PREFREEZE_HASH_MISMATCH abort" >> "$LOG"; exit 1; }
import sys, json, hashlib
p=sys.argv[1]; d=json.load(open(p))
blob=json.dumps(d["entries"], sort_keys=True).encode()
assert hashlib.sha256(blob).hexdigest()==d["input_manifest_sha256"], "input manifest mismatch"
print("prefreeze input_manifest_sha256 OK", d["input_manifest_sha256"])
PYEOF
nvidia-smi --query-gpu=index,memory.used,memory.total,utilization.gpu --format=csv >> "$LOG" 2>&1

# 1) FIRST label access (guarded one-shot) + 2) prepare
if [ -f "$ROOT/derived/postfreeze_manifest_${SURFACE}.json" ]; then
  echo "=== reuse verified postfreeze derived $SURFACE $(date) ===" >> "$LOG"
else
  echo "=== stage checks/v11_methods/build_fresh_inventory_derived_postfreeze.py $SURFACE $(date) ===" >> "$LOG"
  $PY checks/v11_methods/build_fresh_inventory_derived_postfreeze.py "$SURFACE" >> "$LOG" 2>&1 || { echo "STAGE_FAILED postfreeze $(date)" >> "$LOG"; exit 1; }
fi
for stage_cmd in "$SCRIPT prepare $SURFACE"; do
  echo "=== stage $stage_cmd $(date) ===" >> "$LOG"
  $PY $stage_cmd >> "$LOG" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then echo "STAGE_FAILED $stage_cmd rc=$rc $(date)" >> "$LOG"; echo "PIPELINE_ABORT $stage_cmd" >> "$LOG"; exit 1; fi
done

# 3) GPU extract: real CUDA, OOM rc=75 wait-and-retry (initial + <=5 retries)
ok=0
for i in $(seq 1 6); do
  echo "=== extract attempt $i $(date) ===" >> "$LOG"
  nvidia-smi --query-gpu=index,memory.used,memory.total,utilization.gpu --format=csv >> "$LOG" 2>&1
  nvidia-smi --query-compute-apps=pid,used_memory --format=csv >> "$LOG" 2>&1
  $PY $SCRIPT extract "$SURFACE" >> "$LOG" 2>&1
  rc=$?
  if [ $rc -eq 0 ]; then ok=1; echo "EXTRACT_DONE $(date)" >> "$LOG"; break; fi
  if [ $rc -eq 75 ]; then echo "OOM rc=75; sleep 120 then retry" >> "$LOG"; sleep 120; else echo "EXTRACT_FAILED rc=$rc $(date)" >> "$LOG"; break; fi
done
if [ $ok -ne 1 ]; then echo "PIPELINE_ABORT extract" >> "$LOG"; exit 1; fi

# 4) CPU stages: fit ridge (train-only alpha) -> dev_audit -> deploy (one-shot test) -> summarize
for stage in fit dev_audit deploy summarize; do
  echo "=== stage $stage $(date) ===" >> "$LOG"
  $PY $SCRIPT $stage "$SURFACE" >> "$LOG" 2>&1
  rc=$?
  if [ $rc -ne 0 ]; then echo "STAGE_FAILED $stage rc=$rc $(date)" >> "$LOG"; echo "PIPELINE_ABORT $stage" >> "$LOG"; exit 1; fi
  if [ "$stage" = "dev_audit" ] && [ -f "$R/$SURFACE/rejection_summary.json" ]; then
    echo "CANDIDATE_REJECTED stop (correct abstention; no test evaluation)" >> "$LOG"; exit 0
  fi
done
echo "PIPELINE_DONE $SURFACE $(date)" >> "$LOG"
# 5) after BOTH surfaces complete: cross-surface Holm for C-METHOD (C-EVAL separate)
# $PY $SCRIPT combine