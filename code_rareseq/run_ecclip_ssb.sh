#!/usr/bin/env bash
set -euo pipefail
C=/home/ProxyFunctionGap
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
E=/root/rareseq/data/e0
X="$R/e5/ecclip_panel/ssb_matched"
PY=/root/miniconda3/envs/llr_env/bin/python
export HF_HOME=/root/hf_home HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$C/code_rareseq"
if [ ! -s "$X/matching.json" ]; then
  PYTHONPATH=/root/rareseq/pydeps "$PY" ecclip_ssb_windows.py --downloads "$R/e5/ecclip_panel" \
    --transcripts /root/rareseq/data/ref/gencode_v42_parsed/transcripts.tsv \
    --fasta /root/rareseq/data/ref/genome/hg38.fa --out "$X"
fi
bash run_e5_matched_external.sh "$X" SSB SSB_HEK293T_ecCLIP neg2 ecclip-SSB-matched-20261204
"$PY" ecclip_ssb_verify.py --work "$X" --downloads "$R/e5/ecclip_panel" \
  --fasta /root/rareseq/data/ref/genome/hg38.fa --reference /root/rareseq/data/ref/gencode_v42_parsed
echo "EXTERNAL_EVAL_FINISHED $(date -Is)"
