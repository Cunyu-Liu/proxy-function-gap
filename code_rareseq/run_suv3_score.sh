#!/usr/bin/env bash
# SUV3 GSE301408 external scoring runner (pre-registration §7; agent706 C1-C3 closed).
# Usage: run_suv3_score.sh [dryrun|score]
#   dryrun (default): static input/feasibility validation, NO GPU, NO scoring.
#   score: full embed + evaluate matrix; BLOCKED until agent706 code review is
#          acknowledged by setting SUV3_REVIEW_OK=1 (parent instruction 2026-12-06).
#          After each evaluate, suv3_score_verify.py independently recomputes
#          metrics/grid/sentinel/replay from the saved NPZ; only after ALL combos
#          pass and the full-matrix gate passes does suv3_bootstrap.py run and
#          readout become allowed (C2). Partial runs are never produced here (C1).
# After a score run, mirror scores.tsv / source_summary.tsv / verification.json /
# bootstrap tables and ALL suv3_experiments.jsonl records (evaluate/verify/bootstrap) back to the local
# project (artifacts/suv3/scores/ and 实验日志/experiments.jsonl) (R4).
set -euo pipefail
C=/home/ProxyFunctionGap
R=/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap/RARESeq
E=/root/rareseq/data/e0
W=$R/e5/suv3_gse301408
PY=/root/miniconda3/envs/llr_env/bin/python
export HF_HOME=/root/hf_home HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PYTHONPATH=/home/ProxyFunctionGap/code_rareseq:/root/rareseq/pydeps
MODE=${1:-dryrun}
if [ "$MODE" != dryrun ] && [ "$MODE" != score ]; then echo "mode must be dryrun|score"; exit 2; fi
if [ "$MODE" = score ] && [ "${SUV3_REVIEW_OK:-0}" != 1 ]; then
  echo "score mode blocked: agent706 code review pending (set SUV3_REVIEW_OK=1 to unlock)"; exit 2
fi
mkdir -p "$W/panel" "$W/dryrun" "$C/logs"
cd "$W/code"

# Sentinel inputs: first 8 unique source SUPV3L1_K562 windows/negatives (CPU; both modes).
"$PY" - "$E" "$W/panel" <<'PY'
import sys
from pathlib import Path
import pandas as pd
e, x = map(Path, sys.argv[1:3])
for sub, suffix in [("windows", "windows"), ("neg", "negatives")]:
    frame = pd.read_csv(e / sub / f"SUPV3L1_K562.{suffix}.tsv", sep="\t").drop_duplicates("window_id")
    frame.iloc[:8].to_csv(x / f"SUPV3L1_encoder_check.{suffix}.tsv", sep="\t", index=False)
(x / "embed_experiments.txt").write_text("SUV3_Ngn2_ecCLIP\nSUV3_NK_ecCLIP\nSUPV3L1_encoder_check\n")
PY

# Clean embed input: only the six intended files. The panel dir also holds chrM
# subset mirrors ({name}.chrM.windows.tsv) whose names collide under
# e0_g0_models.py's *.windows.tsv glob + split(".")[0] naming and shadow the
# full panels; embed therefore reads this copy directory instead (/teams does not support symlinks).
mkdir -p "$W/embed_input"
for f in SUV3_Ngn2_ecCLIP.windows.tsv SUV3_Ngn2_ecCLIP.negatives.tsv \
         SUV3_NK_ecCLIP.windows.tsv SUV3_NK_ecCLIP.negatives.tsv \
         SUPV3L1_encoder_check.windows.tsv SUPV3L1_encoder_check.negatives.tsv; do
  cp -f "$W/panel/$f" "$W/embed_input/$f"
done

author_of () { local tag=${1#SUV3_}; tag=${tag%_ecCLIP}; echo "GSE301408_SUV3_eCLIP_${tag}-09-04-2025-14-53-49.reproducible_enriched_windows.tsv.gz"; }

# R3: embedding completeness covers BOTH experiments and the sentinel, pos+neg, npy+ids.
embeddings_complete () {
  local dir=$1 model=$2 name
  for name in SUV3_Ngn2_ecCLIP SUV3_NK_ecCLIP SUPV3L1_encoder_check; do
    for kind in pos neg; do
      [ -s "$dir/$name.$kind.$model.npy" ] && [ -s "$dir/$name.$kind.$model.ids" ] || return 1
    done
  done
  return 0
}

run_eval () {
  local enc=$1 model=$2 ck=$3 se=$4 name=$5 track=$6
  local X
  if [ "$MODE" = dryrun ]; then X=$W/dryrun/${enc}_${name}_${track}; else X=$W/scores_${enc}/${name}_${track}; fi
  mkdir -p "$X"
  local extra=()
  if [ "$MODE" = dryrun ]; then extra+=(--dry-run); fi
  echo "SUV3_${MODE^^} $enc $name $track $(date -Is)"
  "$PY" suv3_ecclip_evaluate.py \
    --windows-dir "$E/windows" --neg-dir "$E/neg" --emb-dir "$se" \
    --positives-audit "$E/positives_audit.tsv" --model "$model" \
    --external "$W/panel" --external-emb "$W/emb_$enc" \
    --checkpoints "$ck" --source-choices "$R/e1_tail_cross_cell_20261204/$enc/source_validation.tsv" \
    --leakage-dir "$W/leakage" --author-windows "$W/downloads/$(author_of "$name")" \
    --external-name "$name" --track "$track" --out "$X" \
    --log "$C/logs/suv3_experiments.jsonl" --data-version suv3-gse301408-20261206 ${extra[@]+"${extra[@]}"}
  if [ "$MODE" = score ]; then
    echo "SUV3_VERIFY $enc $name $track $(date -Is)"
    "$PY" suv3_score_verify.py --combo "$X" \
      --panel "$W/panel" --leakage-dir "$W/leakage" \
      --downloads "$W/downloads" --author-file "$(author_of "$name")" \
      --emb-dir "$se" --external-emb "$W/emb_$enc" --checkpoints "$ck" \
      --source-choices "$R/e1_tail_cross_cell_20261204/$enc/source_validation.tsv" \
      --windows-dir "$E/windows" --neg-dir "$E/neg" --positives-audit "$E/positives_audit.tsv" \
      --external-name "$name" --track "$track" --model "$model" \
      --log "$C/logs/suv3_experiments.jsonl"
  fi
}

if [ "$MODE" = score ]; then
  for enc in rnafm rinalmo; do
    if [ "$enc" = rnafm ]; then
      model=rnafm; ck=$R/e1_main_strict3train_p20_v2; se=$E/emb; need=2400
    else
      model=rinalmo-giga; ck=$R/e1_rinalmo_main_strict3train_p20_v1/main
      se=$R/e1_rinalmo_main_strict3train_p20_v1/embeddings; need=5200
    fi
    if embeddings_complete "$W/emb_$enc" "$model"; then
      echo "embeddings complete for $enc (Ngn2+NK+sentinel, pos+neg); skipping embed"
    else
      rm -f "$W/emb_$enc"/SUV3_Ngn2_ecCLIP.* "$W/emb_$enc"/SUV3_NK_ecCLIP.* "$W/emb_$enc"/SUPV3L1_encoder_check.*
      while [ "$(nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i 0)" -lt "$need" ]; do sleep 45; done
      echo "SUV3_EMBED $enc $(date -Is)"
      if [ "$enc" = rnafm ]; then
        PYTHONPATH=/root/rareseq/pydeps /root/miniconda3/envs/codonflow/bin/python -u "$C/code_rareseq/e0_g0_models.py" embed \
          --model rnafm --windows-dir "$W/embed_input" --neg-dir "$W/embed_input" \
          --exps-file "$W/panel/embed_experiments.txt" --batch 64 --out "$W/emb_$enc" \
          --stage E1 --data-version suv3-gse301408-20261206 --log "$C/logs/suv3_experiments.jsonl"
      else
        PYTHONPATH=/root/rnaft/pypath:/root/rareseq/pydeps "$PY" -u "$C/code_rareseq/e1_rinalmo_embed.py" \
          --model-path /root/hf_home/hub/models--multimolecule--rinalmo-giga/snapshots/2a71f6f98fb41dd2e6542a5e131d3778111d1468 \
          --windows-dir "$W/embed_input" --neg-dir "$W/embed_input" \
          --exps-file "$W/panel/embed_experiments.txt" --batch 16 --out "$W/emb_$enc" \
          --data-version suv3-gse301408-20261206 --log "$C/logs/suv3_experiments.jsonl"
      fi
      embeddings_complete "$W/emb_$enc" "$model" || { echo "embeddings incomplete after embed"; exit 1; }
    fi
    for name in SUV3_Ngn2_ecCLIP SUV3_NK_ecCLIP; do
      for track in neg1c neg2; do
        run_eval "$enc" "$model" "$ck" "$se" "$name" "$track"
      done
    done
  done
  echo "SUV3_FULL_MATRIX_VERIFY $(date -Is)"
  "$PY" suv3_score_verify.py --scores-root "$W" --log "$C/logs/suv3_experiments.jsonl"
  echo "SUV3_BOOTSTRAP $(date -Is)"
  "$PY" suv3_bootstrap.py --scores-root "$W" --out "$W/bootstrap" --log "$C/logs/suv3_experiments.jsonl"
else
  for enc in rnafm rinalmo; do
    if [ "$enc" = rnafm ]; then
      model=rnafm; ck=$R/e1_main_strict3train_p20_v2; se=$E/emb
    else
      model=rinalmo-giga; ck=$R/e1_rinalmo_main_strict3train_p20_v1/main
      se=$R/e1_rinalmo_main_strict3train_p20_v1/embeddings
    fi
    for name in SUV3_Ngn2_ecCLIP SUV3_NK_ecCLIP; do
      for track in neg1c neg2; do
        run_eval "$enc" "$model" "$ck" "$se" "$name" "$track"
      done
    done
  done
fi
echo "SUV3_${MODE^^}_ALL_DONE $(date -Is)"
