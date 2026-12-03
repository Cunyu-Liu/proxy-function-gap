# Replaying the GFP calibration experiments

The endpoint is the number of fluorescence measurements and the fraction of the brightest tenth recovered from fixed, previously measured inventories. Counts and all 200 paired pilot draws per external scaffold are in [the results directory](../../docs/gfp_calibration_order_20261203). The GFP manuscript source and figure data are in [the paper directory](../../paper/gfp_preprint_20261203).

## Specifications and data

The original avGFP experiment was specified at `1e6e658`. The three-scaffold external comparison was fixed at `7079f0a`, and removal of the one exact source-training overlap was specified at `c32a2c1`, before external evaluation. The 400-measurement pilot protocol at `d6ec7ce` followed the external result. The fixed-arm 0.05 analysis was added after seeing the primary pilot comparison. See the R10 entries in [the handover](../../HANDOVER_20261201.md).

The team store is `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap`. The recorded run is `paper1_gfp_calibration_order_v1` under that directory. Full external scores and pilot records are under its `orthologs/<scaffold>/` directories. `delivery/` contains the typeset papers, figures and meeting slides.

- Source brightness and amino-acid variants come from the Sarkisyan avGFP experiment distributed as ProteinGym's `GFP_AEQVI_Sarkisyan_2016.csv`. The existing team assets required here are `scenario_gfp_v1/{raw,learner,evaluator,training}/` and `paper1_rgs_multisurface_v2/results/cache/scenario_gfp.npz`. The cache preserves the original split, labels and scores. Five archived CNN checkpoints under `cnn_c32_k9_lr0.001_wd0.001_do0.1` are required for exact replay. The archive must be accessible separately from the git checkout. [Primary study](https://doi.org/10.1038/nature17995) · [ProteinGym](https://proteingym.org/)
- External protein-level mean brightness and native WT sequences come from Gonzalez Somermeyer and colleagues' three newly measured scaffolds. The published study is CC BY 4.0. The upstream Git repository carries a GPL v3 license. The upstream avGFP re-release is excluded. Raw files are obtained from the pinned upstream revision below. [Primary study and source data](https://elifesciences.org/articles/75842) · [Repository and license](https://github.com/aequorea238/Orthologous_GFP_Fitness_Peaks/tree/4bb2791013567442a8ea4d7735ca79311502bdee)
- Each record is one amino-acid genotype. All three external inventories use standard equal-length substitutions with finite measured fluorescence. Native coordinates are zero-based. Per-scaffold counts before and after filtering, counts by mutation order and biological support per genotype are in `calibration.json`. Excluded notation classes, exact matches and one-substitution neighbors are in `data_quality.json`. Labels are compared within a scaffold.

## Server replay

Run this in Bash with the team data mounted and the project checkout at `/home/proxy-function-gap`. The original model jobs used an RTX 5090, CUDA 12.8 and PyTorch 2.7.1+cu128. Use a new output directory to preserve the original frozen calibration and evaluation. The ridge solution is analytic. The CNN weights are loaded from the five existing checkpoints and receive no updates. Independent GPU scoring jobs run concurrently. Thresholds for all three external scaffolds are saved before any external evaluation.

```bash
set -euo pipefail
cd /home/proxy-function-gap/scripts/gfp_calibration_order
py=/root/miniconda3/envs/lucaone_cu128/bin/python
team=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap
export GFP_CALIBRATION_OUTPUT
GFP_CALIBRATION_OUTPUT=$(mktemp -d "$team/gfp_calibration_replay.XXXXXX")
mkdir -p "$GFP_CALIBRATION_OUTPUT/orthologs"
raw=https://raw.githubusercontent.com/aequorea238/Orthologous_GFP_Fitness_Peaks/4bb2791013567442a8ea4d7735ca79311502bdee/data
for file in final_datasets/amacGFP_cgreGFP_ppluGFP2__final_aminoacid_genotypes_to_brightness.csv alignments/avGFP_amacGFP_cgreGFP_ppluGFP2__protein_sequences.fasta
do
    curl -fsSL "$raw/$file" -o "$GFP_CALIBRATION_OUTPUT/orthologs/${file##*/}"
done
"$py" score.py cnn > "$GFP_CALIBRATION_OUTPUT/cnn.log" 2>&1 & cnn_pid=$!
"$py" score.py ridge > "$GFP_CALIBRATION_OUTPUT/ridge.log" 2>&1 & ridge_pid=$!
wait "$cnn_pid"
wait "$ridge_pid"
"$py" evaluate.py calibrate
"$py" evaluate.py evaluate
pids=()
for gene in amacGFP cgreGFP ppluGFP2
do
    "$py" orthologs.py calibrate "$gene" > "$GFP_CALIBRATION_OUTPUT/orthologs/$gene.log" 2>&1 &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
for gene in amacGFP cgreGFP ppluGFP2
do
    "$py" orthologs.py evaluate "$gene"
    "$py" target_pilot.py "$gene"
done
"$py" verify_counts.py
"$py" data_quality.py
```

The development-score audit stops the calculation if the frozen models are not reconstructed within their specified tolerances. `verify_counts.py` independently recomputes the primary panels and 1,800 recorded pilot-policy rows, then writes the equal-allowance comparison. `data_quality.py` counts exact source-training matches, external test sequences at Hamming distance one from source training, and test variants one substitution from matched or complete fourth-order calibration panels. Higher-dimensional homology and phylogenetic independence are outside this check.

## Rebuilding the manuscripts and figures

From the repository root with Python, pandas, Matplotlib and Tectonic installed:

```bash
python paper/gfp_preprint_20261203/build_figures.py docs/gfp_calibration_order_20261203
tectonic paper/gfp_preprint_20261203/main.tex
python paper/rgs_preprint_r10_20261203/build.py paper/neurips_submission_20261201 paper/v13_methods_20261201
```

The first command produces the exact plotting tables and PDF, SVG and PNG versions of both figures. The editable group presentation is rebuilt with Node and the installed Codex artifact-tool package using `node paper/gfp_preprint_20261203/build_meeting.mjs docs/gfp_calibration_order_20261203 gfp_meeting.pptx`. The presentation uses Microsoft YaHei. Authorship and release metadata await the authors' entries.
