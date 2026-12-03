#!/usr/bin/env bash
set -euo pipefail
PY=/root/miniconda3/envs/codonflow/bin/python
ROOT=/home/ProxyFunctionGap
W=$ROOT/code_rareseq
DATA=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/external_benchmarks/cafa/cafa3_timeholdout_v2
V1BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/cafa3_timeholdout_esmc300m_p20_v1
BASE=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq/cafa3_timeholdout_esmc300m_p20_v2
EMB=$BASE/embeddings
SMOKE=$BASE/smoke
RUNS=$BASE/runs
LOGDIR=$ROOT/logs/cafa3_esmc300m_p20_v2
STATUS=$LOGDIR/driver.status
CUDA_LOCK=$ROOT/logs/e1_finetune_cuda_train.lock
export PYTHONPATH=/root/rareseq/pydeps
export HF_HOME=/root/hf_home
export HF_HUB_OFFLINE=1
export TOKENIZERS_PARALLELISM=false
export CUDA_VISIBLE_DEVICES=0
export OMP_NUM_THREADS=4
export MKL_NUM_THREADS=4
mkdir -p "$SMOKE" "$RUNS" "$LOGDIR"
# v2 sequences are identical to v1; reuse the audited v1 embeddings (FUSE has no symlinks, so copy).
if [ ! -e "$EMB/.complete" ]; then mkdir -p "$EMB"; cp -a "$V1BASE/embeddings/." "$EMB/"; fi
cd "$W"
exec 9>"$LOGDIR/driver.lock"
if ! flock -n 9; then
  echo "another CAFA3 v2 driver holds the lock" >&2
  exit 0
fi
owns_cuda_lock=0
release_cuda() {
  if [ "$owns_cuda_lock" -eq 1 ]; then
    rm -f "$CUDA_LOCK/owner"
    rmdir "$CUDA_LOCK"
    owns_cuda_lock=0
  fi
}
on_exit() {
  local rc=$?
  release_cuda
  if [ "$rc" -ne 0 ]; then echo "FAILED rc=$rc $(date -Is)" > "$STATUS"; fi
}
trap on_exit EXIT
set_status() { echo "$1 $(date -Is)" > "$STATUS"; }

gpu_ready() {
  local free ram
  free=$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)
  ram=$(awk '/MemAvailable/{print int($2/1048576)}' /proc/meminfo)
  [ "$free" -ge "$1" ] && [ "$ram" -ge "$2" ]
}

gpu_wait() {
  until gpu_ready "$1" "$2"; do
    echo "RESOURCE_WAIT required_free=$1 MiB required_ram=$2 GiB $(date -Is)"
    sleep 300
  done
}

acquire_cuda() {
  local need=$1 label=$2
  while true; do
    gpu_wait "$need" 12
    if mkdir "$CUDA_LOCK" 2>/dev/null; then
      owns_cuda_lock=1
      echo "$label $$" > "$CUDA_LOCK/owner"
      if gpu_ready "$need" 12; then return 0; fi
      release_cuda
    fi
    sleep 60
  done
}

if [ ! -f "$SMOKE/CUDA_ACCEPTED" ]; then
set_status "RUNNING CUDA embedding smoke"
gpu_wait 10000 16
"$PY" cafa3_esmc_embed.py --data-dir "$DATA" --out "$SMOKE/embeddings" \
  --splits t0,t1 --limit 4 --batch 2 --max-length 512 > "$LOGDIR/smoke_embed.log" 2>&1
"$PY" - "$DATA" "$SMOKE/embeddings" > "$LOGDIR/smoke_verify.log" 2>&1 <<'PY'
import json
import sys
import numpy as np
import torch
from cafa3_esmc_embed import read_fasta
root, emb = sys.argv[1:]
report = {"cuda": torch.cuda.is_available(), "device": torch.cuda.get_device_name(0), "splits": {}}
assert report["cuda"]
for split, fasta in (("t0", "t0.fasta"), ("t1", "t1_benchmark.fasta")):
    expected, _ = read_fasta(f"{root}/{fasta}")
    saved = open(f"{emb}/{split}_ids.tsv").read().splitlines()
    array = np.load(f"{emb}/{split}.npy")
    assert saved == expected[:4]
    assert array.shape == (4, 960) and np.isfinite(array).all()
    report["splits"][split] = {"ids": saved, "shape": list(array.shape), "all_finite": True}
x = torch.from_numpy(np.load(f"{emb}/t0.npy").astype(np.float32)).cuda()
y = torch.zeros((4, 3), device="cuda"); y[:, 0] = 1
head = torch.nn.Linear(960, 3).cuda()
loss = torch.nn.functional.binary_cross_entropy_with_logits(head(x), y)
loss.backward()
assert torch.isfinite(loss) and all(p.grad is not None and torch.isfinite(p.grad).all() for p in head.parameters())
report["bce_backward"] = {"loss": float(loss.detach()), "finite_gradients": True}
with open(f"{emb}/../cuda_smoke.json", "w") as handle:
    json.dump(report, handle, indent=2)
print(json.dumps(report))
PY
date -Is > "$SMOKE/CUDA_ACCEPTED"
fi
if [ ! -f "$EMB/.complete" ]; then
set_status "CUDA_SMOKE_ACCEPTED; RUNNING full t0+t1 embedding"
gpu_wait 10000 24
"$PY" cafa3_esmc_embed.py --data-dir "$DATA" --out "$EMB" --splits t0,t1 \
  --batch 16 --max-length 512 > "$LOGDIR/full_embed.log" 2>&1
date -Is > "$EMB/.complete"
fi

for fold in 0 1 2; do
  for track in main id30 id50 id90; do
    for ontology in MFO BPO CCO; do
      out=$RUNS/fold${fold}/${track}/${ontology}
      log=$LOGDIR/fold${fold}_${track}_${ontology}.log
      if [ -f "$out/.complete" ] && [ -s "$out/summary.json" ]; then
        echo "SKIP fold=$fold track=$track ontology=$ontology"
        continue
      fi
      set_status "RUNNING fold=$fold track=$track ontology=$ontology"
      # serialize with the LoRA pipeline via the shared CUDA lock to avoid OOM
      # Fold 2/main has the largest training library. Measured batch-512 CUDA
      # reservations were 690/1084/588 MiB for MFO/BPO/CCO, including retrieval.
      need_mib=2048
      if [ "$ontology" = BPO ]; then need_mib=2560; fi
      acquire_cuda "$need_mib" "cafa_v2 fold$fold $track $ontology"
      "$PY" cafa3_esmc_baselines.py --data-dir "$DATA" --emb-dir "$EMB" --out "$out" \
        --fold "$fold" --track "$track" --ontology "$ontology" --seeds 0,1,2 \
        --epochs 1000 --patience 20 --min-delta 0.0001 --batch 512 \
        > "$log" 2>&1
      release_cuda
      test -s "$out/summary.json"
      date -Is > "$out/.complete"
    done
  done
done
set_status "RUNNING independent audit"
"$PY" cafa3_esmc_audit.py --run-root "$BASE" --data-dir "$DATA" \
  > "$LOGDIR/final_audit.log" 2>&1
set_status "ALL_DONE"
echo "CAFA3_ESMC_BASELINES_V2_ALL_DONE $(date -Is)"