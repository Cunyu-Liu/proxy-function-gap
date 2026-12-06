#!/usr/bin/env bash
# SUV3 GSE301408 pre-scoring leakage gate (C5): audit only, no scoring.
set -euo pipefail
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
W=$R/e5/suv3_gse301408
PY=/root/miniconda3/envs/llr_env/bin/python
export PYTHONPATH=/home/ProxyFunctionGap/code_rareseq:/root/rareseq/pydeps
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$W/leakage"
cd "$W/code"
"$PY" suv3_leakage_audit.py --panel "$W/panel" \
  --e0 /root/rareseq/data/e0 \
  --ref /root/rareseq/data/ref/gencode_v42_parsed \
  --out "$W/leakage"
echo "SUV3_LEAKAGE_DONE $(date -Is)"