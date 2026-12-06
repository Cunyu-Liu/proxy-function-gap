#!/usr/bin/env bash
# SUV3 (SUPV3L1) GSE301408 third-protein external panel: build + audit only.
# Primary Ngn2, secondary NK; fixed offsets/seed; no scoring, no checkpoint loading.
set -euo pipefail
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
W=$R/e5/suv3_gse301408
PY=/root/miniconda3/envs/llr_env/bin/python
export PYTHONPATH=/home/ProxyFunctionGap/code_rareseq:/root/rareseq/pydeps
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$W/downloads" "$W/code" "$W/panel"
cd "$W/code"
if [ ! -s "$W/panel/matching.json" ]; then
  "$PY" suv3_ecclip_background.py --downloads "$W/downloads" \
    --ref /root/rareseq/data/ref/gencode_v42_parsed \
    --fasta /root/rareseq/data/ref/genome/hg38.fa --out "$W/panel"
fi
"$PY" suv3_panel_verify.py --downloads "$W/downloads" \
  --ref /root/rareseq/data/ref/gencode_v42_parsed \
  --fasta /root/rareseq/data/ref/genome/hg38.fa --panel "$W/panel"
echo "SUV3_PANEL_DONE $(date -Is)"