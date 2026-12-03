# Cross-task gate and scorer ablations

The first specification is in commit `f3a8f2d` of [the project handover](../../HANDOVER_20261201.md). The extra frozen v3.1 degeneracy comparator is documented at `1ce53b3`. The controlled two-condition policy uses the same exact best-of-16 utility and tie-neutral tail recall as its ablation. The guarded variant reapplies the historical 50% tie-group rule to that controlled comparator. Its estimator differs from the historical seeded evaluator.

The original run is in `/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_gate_cross_task_v1`. The project checkout is `/home/proxy-function-gap`. Each experiment is reproducible from a new output folder with `GATE_CROSS_TASK_OUTPUT`. Full draw records, raw inputs, fitted models and convergence traces belong in the team store. The archived source biology portfolios require the project store. Its fixed data versions and studies are described in the handover. The GFP orthologs use the frozen R10 exclusion of one exact source-training overlap.

The program reads archived score tables for fluorescence screening, the human GCK interaction assay, the GBA1 functional assay and the RAD51D fitness assay. The four fluorescent proteins form a single family in the six-family mean. The two independent engineering sources are the UCI [concrete](https://archive.ics.uci.edu/dataset/165/concrete+compressive+strength) and [airfoil](https://archive.ics.uci.edu/dataset/291/airfoil+self+noise) datasets. Use the compact CSV tables linked below with their original column names. All clinical-source observations remain under the original access conditions.

## Running on the team GPU server

Use Bash in `/home/proxy-function-gap/scripts/gate_cross_task`. Python requires NumPy, pandas, SciPy, PyTorch with CUDA, and CUDA-enabled XGBoost with CuPy. The recorded fits ran on a second RTX 5090 with the shared team mount, Python 3.10, PyTorch 2.11.0+cu128, XGBoost 3.2.0 and CuPy 13.6.0. Its Python executable was `/root/miniconda3/envs/llr_env/bin/python`. The first node used `/root/miniconda3/envs/lucaone_cu128/bin/python` for evaluation. The XGBoost device path accepts and returns CuPy arrays; the PyTorch kernels allocate on CUDA explicitly. CuPy was installed separately into the recorded run's `runtime/` directory. The engineering model jobs and the three fluorescence scorers are independent; run them concurrently when working memory is available.

```bash
set -eu
py=/root/miniconda3/envs/lucaone_cu128/bin/python
team=/teams/HoulabData_1788502323/liucunyu/proxy_function_gap
export GATE_CROSS_TASK_OUTPUT
GATE_CROSS_TASK_OUTPUT=$(mktemp -d "$team/gate_cross_task_replay.XXXXXX")
export PYTHONPATH="$team/paper1_gate_cross_task_v1/runtime${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
mkdir -p "$GATE_CROSS_TASK_OUTPUT"/{raw,models,logs,results}
for id in 165 291; do
    curl -fsSL "https://archive.ics.uci.edu/static/public/$id/data.csv" -o "$GATE_CROSS_TASK_OUTPUT/raw/r11_uci_${id}.csv"
done
for name in concrete airfoil additive interaction boost; do
    "$py" -u models.py "$name" > "$GATE_CROSS_TASK_OUTPUT/logs/$name.log" 2>&1
done
"$py" run.py panels
"$py" run.py summary
"$py" run.py architecture
"$py" verify.py math
"$py" verify.py kernel
```

## Estimands and verification

For a fixed inventory, the utility of a scoring arm is the expected observed label of its highest-scoring candidate among a simple random sample of 16 without replacement. Each tied score group shares its probability mass equally. `verify.py math` exhaustively checks 4,845 subsets of a 20-row tied example and independently reconstructs a held-out seed of every completed task using integer binomial coefficients. The code also checks the direction of all saved decisions. The oracle uses only the remaining evaluation rows. Source-only policies require no target labels; target policies buy 200. All strategies are compared on the identical remaining inventory.

The two fluorescence kernels fit a squared-error, L2-regularized model. The feature map is an intercept, single-mutation indicators, and, for the interaction variant, their distinct observed pairs. Every training row contains one or two mutations, and each observed pair occurs in only one training row. Eliminating that row's pair coefficient exactly gives a weighted primal solve with weight λ/(1+λ) on double substitutions. The fitted coefficient for an observed pair is the residual of its additive prediction divided by (1+λ). `verify.py kernel` reconstructs held-out scores from the corresponding dual kernel identity. The tree model uses validation RMSE and its observed best iteration for a full-data refit. All new scoring models use only training rows when tuning; the historic CNN had a separate original selection budget.

The scientific report links the exact counts and normalized regret with the original criteria. The two engineering inventories contain disjoint condition groups across original training, development and target splits; a pilot and remaining rows may share a group within the same target inventory. Technical draws do not estimate between-laboratory uncertainty. For the old multi-surface result, leave-one-surface-out shares related surfaces across folds, so its 13/17 estimate does not establish performance on a new family.

The follow-up in `7b85189` replaces the constant one-hot comparator on three known human tasks with archived ESM-2 8M predictions, against the 35M primary. Run `python run.py panels scale_GCK scale_GBA1 scale_RAD51D` followed by `python run.py scale`. Its three-task mean is stored separately from the nine-inventory factorial.

The post-result engineering diagnosis in `4f3dfe8` uses `python complement.py` to compare the pilot and complementary target inventory. The stored `engineering_complement.json` measures the signed gap and ranks for the original 200 seeds.

The archived development scores for the three new GFP models are constant. Run `python feature_support.py` to reconstruct how many exact mutation indicators and pairs are shared with train. Undefined development Spearman coefficients are stored as empty cells in `architecture.csv`. The original technical pools have 1,000 test rows each.

The numeric tables in the report can be regenerated with `python make_tables.py /path/to/results-directory` once both analyses have finished.
