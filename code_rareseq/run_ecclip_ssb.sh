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
"$PY" - "$E" "$X" <<'PY'
import pandas as pd, sys
from pathlib import Path
e,x=map(Path,sys.argv[1:])
for sub,suffix in [("windows","windows"),("neg","negatives")]:
    frame=pd.read_csv(e/sub/f"SSB_K562.{suffix}.tsv",sep="\t").drop_duplicates("window_id")
    frame.iloc[:8].to_csv(x/f"SSB_encoder_check.{suffix}.tsv",sep="\t",index=False)
(x/"embed_experiments.txt").write_text("SSB_HEK293T_ecCLIP\nSSB_encoder_check\n")
PY
for enc in rnafm rinalmo; do
  if [ -s "$X/scores_$enc/embedding_check.json" ] && [ -s "$X/scores_$enc/scores.tsv" ]; then continue; fi
  if [ "$enc" = rnafm ]; then
    ck="$R/e1_main_strict3train_p20_v2"; se="$E/emb"; model=rnafm; need=2400
  else
    ck="$R/e1_rinalmo_main_strict3train_p20_v1/main"; se="$R/e1_rinalmo_main_strict3train_p20_v1/embeddings"; model=rinalmo-giga; need=5200
  fi
  while [ "$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)" -lt "$need" ]; do sleep 45; done
  echo "EXTERNAL_EMBED $enc $(date -Is)"
  if [ "$enc" = rnafm ]; then
    PYTHONPATH=/root/rareseq/pydeps /root/miniconda3/envs/codonflow/bin/python -u e0_g0_models.py embed --model rnafm --windows-dir "$X" --neg-dir "$X" --exps-file "$X/embed_experiments.txt" --batch 64 --out "$X/emb_$enc" --stage E1 --data-version ecclip-SSB-matched-20261204 --log "$C/logs/ecclip_ssb_experiments.jsonl"
  else
    PYTHONPATH=/root/rnaft/pypath:/root/rareseq/pydeps "$PY" -u e1_rinalmo_embed.py --model-path /root/hf_home/hub/models--multimolecule--rinalmo-giga/snapshots/2a71f6f98fb41dd2e6542a5e131d3778111d1468 --windows-dir "$X" --neg-dir "$X" --exps-file "$X/embed_experiments.txt" --batch 16 --out "$X/emb_$enc" --data-version ecclip-SSB-matched-20261204 --log "$C/logs/ecclip_ssb_experiments.jsonl"
  fi
  PYTHONPATH=/root/rareseq/pydeps "$PY" -u ecclip_ssb_evaluate.py --windows-dir "$E/windows" --neg-dir "$E/neg" --emb-dir "$se" --positives-audit "$E/positives_audit.tsv" --model "$model" --external "$X" --external-emb "$X/emb_$enc" --checkpoints "$ck" --source-choices "$R/e1_tail_cross_cell_20261204/$enc/source_validation.tsv" --out "$X/scores_$enc"
done
"$PY" ecclip_ssb_verify.py --work "$X" --downloads "$R/e5/ecclip_panel" \
  --fasta /root/rareseq/data/ref/genome/hg38.fa --reference /root/rareseq/data/ref/gencode_v42_parsed
echo "EXTERNAL_EVAL_FINISHED $(date -Is)"
