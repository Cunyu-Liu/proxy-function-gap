#!/usr/bin/env bash
# TROVE2 alternative-background sensitivity: rebuild local negatives with fixed
# offset/seed variants, score with frozen checkpoints and frozen source k choices,
# then independently replay every metric. No training, no selection on external data.
set -euo pipefail
C=/home/ProxyFunctionGap
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
PY=/root/miniconda3/envs/llr_env/bin/python
export HF_HOME=/root/hf_home HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=/root/rareseq/pydeps
cd "$C/code_rareseq"
SRC=$R/e5/ro60_iclip_2015
ROOT=$SRC/altbg
CROSSMAP=$(command -v CrossMap || command -v CrossMap.py || echo /root/rareseq/pydeps/bin/CrossMap)
mkdir -p "$ROOT" "$C/logs"

run_variant () {
  local name=$1 seed=$2; shift 2
  local offsets=("$@")
  local X=$ROOT/$name
  mkdir -p "$X"
  echo "ALT_BG_BEGIN $name $(date -Is)"
  if [ ! -s "$X/matching.json" ]; then
    "$PY" ro60_iclip_background.py --centers "$SRC/peak_centers/GM12878/windows.tsv" \
      --raw "$SRC/GSM1863313_GM12878_peaks.bed.gz" \
      --chain /root/rareseq/data/ref/hg19ToHg38.over.chain.gz \
      --crossmap "$CROSSMAP" \
      --ref /root/rareseq/data/ref/gencode_v42_parsed \
      --fasta /root/rareseq/data/ref/genome/hg38.fa --out "$X" \
      --seed "$seed" --offsets "${offsets[@]}"
  fi
  bash run_e5_matched_external.sh "$X" TROVE2 TROVE2_GM12878_iCLIP neg1c "ro60-altbg-$name-20261205"
  local abs=()
  for o in "${offsets[@]}"; do abs+=("${o#-}"); done
  "$PY" ecclip_ssb_verify.py --work "$X" --downloads "$SRC" \
    --fasta /root/rareseq/data/ref/genome/hg38.fa \
    --reference /root/rareseq/data/ref/gencode_v42_parsed \
    --rbp TROVE2 --offsets "${abs[@]}"
  echo "ALT_BG_DONE $name $(date -Is)"
}

run_variant far    20261204 -2500 -2000 -1500 1500 2000 2500
run_variant reseed 20261205 -1000 -750 -500 500 750 1000
run_variant near   20261204 -450 -400 400 450
echo "ALT_BG_ALL_DONE $(date -Is)"