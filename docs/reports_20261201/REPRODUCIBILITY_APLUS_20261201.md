# 可复现性 A+ 包 · 环境 pin + 数据可得性脚本 · 2026-12-01

> 任务：八维终评指定的可执行 A+ 动作之一——把 **reproducibility 维从 A 推到 A+**。
> 范围：(1) 远端 conda 环境 pin + GPU/CUDA 记录；(2) 六个外部表面的可执行下载+审计脚本（dry-run 模式）；(3) 英文 `DATA_AVAILABILITY.md`（可粘贴论文）；(4) 三轮独立核验。
> 纪律执行：**未跑任何训练、未下载任何 RAW/大文件**；冻结协议与 `run_*_external.py` 全部**只读提取**，未重写、未修改；远端仓库 HEAD `54420bb` 未动（终检工作树干净）。

---

## 1. 做了什么

### 1.1 环境 pin（远端只读导出）

远端 `px2-jcy.matpool.com:29874`，conda env `lucaone_cu128`：

- `conda env export -n lucaone_cu128 --no-builds`（156 行）→ `deliverables/reports/docs/reproducibility/conda_env_lucaone_cu128.yml`
- `pip freeze`（120 个精确版本包）→ `deliverables/reports/docs/reproducibility/requirements_freeze.txt`
- `nvidia-smi` 全文 + GPU 查询 CSV + torch/CUDA 探针 + OS/内核信息 → 同目录 `nvidia_smi.txt`、`gpu_info.csv`、`torch_cuda_info.txt`、`os_release.txt`、`uname.txt`

**关键环境数字**（全部来自导出件原文）：

| 项 | 值 |
|---|---|
| Python | 3.10.22（GCC 14.3.0） |
| torch | 2.7.1+cu128（torch.version.cuda 12.8） |
| cuDNN | 90701（9.7.1） |
| transformers / tokenizers | 4.49.0 / 0.21.4 |
| numpy / scipy / pandas | 2.2.6 / 1.15.3 / 2.3.3 |
| scikit-learn / pytest | 1.7.2 / 9.1.1 |
| GPU | NVIDIA GeForce RTX 5090，32,607 MiB，compute capability **(12, 0)**（sm_120） |
| driver / CUDA（nvidia-smi） | **595.84 / 13.2** |
| cuda_available | True（真实 CUDA 探针确认） |
| OS / 内核 | Ubuntu（glibc 2.31），Linux 5.15.0-161-generic x86_64 |

确定性运行要求（与冻结协议 `compute_environment` 一致，已写入 DATA_AVAILABILITY）：`CUBLAS_WORKSPACE_CONFIG=:4096:8`、`PYTHONPATH=checks`、`torch.use_deterministic_algorithms(True)`、`cudnn.deterministic=True`、真实 CUDA（CPU 静默降级即停）、pandas 回读 `float_precision="round_trip"`。

### 1.2 六面数据可得性脚本（本地新建 `scripts/data_download/`）

8 个 Python 文件（**stdlib-only，Python ≥ 3.9**，无 pandas/numpy 依赖）+ README：

| 脚本 | 表面 | accession | 许可（如实记录） |
|---|---|---|---|
| `download_gba1.py` | GBA1 收益面 | MaveDB `urn:mavedb:00001327-a-1` + GSE346421 | CC0 |
| `download_rad51d.py` | RAD51D 收益面 | GSE312720 + DOI 10.1038/s41467-026-77941-y | CC BY-NC-ND 4.0（文章）；GEO suppl NCBI 政策；非商业研究 |
| `download_rbm20.py` | RBM20 边界面 | MaveDB `00001332-a-2`/`-a-1` + GSE348647 | CC BY 4.0 |
| `download_etis.py` | eTIS 边界面 | GSE324577（13 个 processed 表） | GEO 公开；**无显式数据许可**（不冒称 CC0） |
| `download_gse349290.py` | 5'UTR polysome 边界面 | GSE349290 | GEO 公开；无显式许可 |
| `download_gse304851.py` | GCK 错义收益面 | GSE304851 | GEO 公开；无显式许可 |
| `common.py` / `run_all.py` | 共享探测/哈希/审计框架 + 六面编排 | — | — |

每个脚本含：**accession / 精确 URL / 预期文件名 / 冻结字节数 / 冻结 SHA-256 / 许可 / 重构步骤（指向原 `checks/v11_methods/` 脚本，只读引用）/ 审计断言**。三种模式：

- `--mode dry-run`（默认）：HEAD / 1-byte Range GET 探测 URL 可达性 + GEO filelist/目录索引 + MaveDB/UniProt 元数据；**不下载文件体**；服务器通告字节数与冻结大小逐一比对。
- `--mode download`：逐件下载 + 冻结 SHA-256/字节数断言（失配即中止）+ 结构审计。
- `--mode audit-local`：对已有冻结副本做哈希+结构审计，零网络。

**审计断言全部取自冻结协议**并在本地冻结副本上实际重算通过（不是抄数字）：

- GBA1：P04062 536aa 序列 SHA；raw 10,410 行 → kept **9,886**/536 位置、Ter 524、ref 错配 **0**、score 区间、barcode≥3 **8,607**、p<0.05 **4,427**。
- RAD51D：O75771 328aa；aa_counts 20,631 行/6,877 unique；**低丰度 154 由 cpm≤100 独立重算**；paper 6,888 行 → MIS+有分数+过滤 **6,205**/328 位置。
- RBM20：Q5T481 1,227aa 与 NP_001127835.2 同 isoform；domain offset **838** 精确串匹配；splice **1,867** / loc **1,865**、共享 **1,850** / union 1,882；逐行域+全长双参考断言、无重复/NaN；benign-10 均值 loc≈0.0136 / splice≈0.2000；跨终点 Spearman≈0.034。
- eTIS：library1 sha `bdf1808c…`；9,685 unique → NaN 541 / CTG 21 / 短类 1,809（NaN 后 1,806）→ eligible **7,319**；suffix50 簇 **3,774**；`sha256('etis20261201:'+key)` 60/20/20 → 簇 2,264/754/756、行 **4,372/1,555/1,392**（label-free 重算）。
- GSE349290：RAW.tar sha `78532c26…`/2,211,840 B；tar 12 成员（LIB-3/5 各 6）；LIB-5 每文件 **6,237** 数据行；parsed 6,231 / tiles 1,203；efetch URL 模板（GRCh38，155nt tile）。
- GSE304851：raw 8,387 数据行（去注释行）；derived sha `f492065a…`；7,642 = 391 同义 + **7,251 错义**/445 位置；WT 465aa sha `996c6c9c…`；**19 个 X 掩码位置逐一吻合**且 X+1 位置无变异行；参考 DNA 从 Kozak ATG（1-based nt 109）翻译与 WT 全部非 X 位置 **0 错配**；逐行序列一致性/唯一 hgvs。

### 1.3 DATA_AVAILABILITY.md（英文，可粘贴论文）

工作区根目录 `DATA_AVAILABILITY.md`：六面 accession/许可/重构代码路径/**8 份冻结协议 SHA-256**（含 GBA1/RAD51D ESM 消融协议）/全部 artifact 哈希与字节数/下载 URL/内部数据与 ESM2 权重来源/**原始数据不入库声明**/环境 pin 与核验指针。

### 1.4 三轮独立核验（脚本 `.pool_staging/repro_aplus_staging/verify_repro_aplus.py`）

| 轮 | 内容 | 检查数 | 失败 |
|---|---|---|---|
| R1 | 8 文件 py_compile + AST 结构；脚本常量↔冻结协议独立比对；DATA_AVAILABILITY 覆盖（协议 SHA/accession/哈希）；环境 pin 完整性+副本逐字节 | **174** | **0** |
| R2 | 六面 dry-run 网络复跑 ↔ 首跑逐面一致；URL 可达集相等；通告大小吻合；结果目录仅 JSON（证实无文件体下载） | **77** | **0** |
| R3 | audit-local 三面冻结副本（83 项结构断言）；RBM20 快照直检；远端 12 raw sha256sum 证据↔协议；17 件交付物 hashlib/shasum 双路径清单 | **61** | **0** |
| 合计 | | **312** | **0** |

**确定性复跑**：R1/R2/R3 各重跑一遍，结果 JSON **逐字节一致**（R3 首版曾自指收录 MANIFEST 自身导致 62≠61，已修复为排除自哈希后稳定 61）。

---

## 2. 关键数字汇总

- dry-run 终态：**6/6 面通过，92 项检查 0 失败**；所有核心 artifact URL 200 可达，服务器通告字节数与冻结大小逐一吻合（GBA1 730,073 / RAD51D xlsx 1,844,961 / aa_counts 183,200 / RBM20 154,054+153,268 / eTIS library1 239,860 / GSE349290 RAW 2,211,840 / GSE304851 174,426+555）。
- audit-local：**eTIS 40 项 + GSE349290 22 项 + GSE304851 21 项 = 83 项 0 失败**（结构断言从 raw 独立重算）。
- 远端只读 sha256sum：**GBA1 2 + RAD51D 4 + RBM20 6 = 12 个 raw 文件与冻结协议逐位一致**（证据 `.pool_staging/repro_aplus_staging/remote_raw_hashes_20261201.json`）。
- 交付物哈希清单：**17 件 / 92,974 字节**，hashlib 与 shasum 双路径 0 失配（`MANIFEST_SHA256_20261201.json`）。
- 环境 pin：conda 156 行 + pip 120 包；RTX 5090 sm_120 / driver 595.84 / CUDA 13.2 / cuDNN 90701。

## 3. dry-run 发现并修复的真实问题（审计价值）

1. **GEO filelist.txt 格式**：实际为制表符 6 列（`File|Archive\tname\tdate\ttime\tsize\ttype`），首版按空白两列解析错误 → 已按真实格式解析。
2. **GSE312720 无 filelist.txt**（404）→ 增加 suppl 目录索引 HTML 回退（名称断言）。
3. **GSE324577 filelist.txt 陈旧**：仅列 3 件（RAW.tar + 2 个 CMV_TSS 表），而 suppl 目录实际含 20+ 件、13 个 RiboScan 表全部直接可达 → 缺名时自动回退目录索引（权威源）。
4. **GSE304851 真实文件名带前缀**：`GSE304851_select_t1_simple_aa.csv.gz` / `GSE304851_sequence.txt.gz`（staging 曾改名 scores.csv.gz/sequence.txt.gz）→ 脚本按真实 GEO URL 修正并保留本地别名；哈希逐位一致证实改名不改内容。
5. **doi.org 429 限流**（bioRxiv DOI，环境性）→ 降为 advisory 检查并如实标注；GEO/MaveDB/UniProt/Springer 主链全部正常。
6. **NCBI efetch 不通告 Content-Length**（chunked）→ 大小断言改为下载时字节级断言，dry-run 记录"未通告"而非误报失败。

## 4. 产物路径

| 产物 | 路径 |
|---|---|
| 环境 pin（7 件） | `deliverables/reports/docs/reproducibility/{conda_env_lucaone_cu128.yml, requirements_freeze.txt, nvidia_smi.txt, gpu_info.csv, torch_cuda_info.txt, os_release.txt, uname.txt}` |
| 哈希清单 | `deliverables/reports/docs/reproducibility/MANIFEST_SHA256_20261201.json` |
| 三轮核验 JSON + 子运行 | `deliverables/reports/docs/reproducibility/verification/round{1,2,3}_results.json`、`dry_run_round2/`、`audit_local_round3/` |
| 六面脚本 + 编排 + README | `scripts/data_download/{common,run_all,download_gba1,download_rad51d,download_rbm20,download_etis,download_gse349290,download_gse304851}.py`、`README.md` |
| 首跑 dry-run 证据 | `scripts/data_download/results/dry_run_20261201/`（6 面 JSON + summary） |
| 英文数据可得性声明 | `DATA_AVAILABILITY.md`（工作区根目录） |
| 核验脚本 + 远端证据 + 导出 staging | `.pool_staging/repro_aplus_staging/{verify_repro_aplus.py, remote_raw_hashes_20261201.json, remote_export/}` |
| 本报告 | `deliverables/reports/docs/REPRODUCIBILITY_APLUS_20261201.md` |

## 5. 诚实限定与遗留问题

**限定（引用本包必须携带）**：

- `--mode download` 已实现但**本任务未执行**（任务纪律：不下载 RAW/大文件）；可达性证据为 dry-run 元数据级 + 冻结副本/远端哈希级。RAD51D xlsx→tsv 提取为文档化步骤（Sup Data 3，header 0-based 行 13），以冻结 TSV 哈希断言保证提取正确性，不绑定提取工具。
- **FASTA 文件级哈希是 advisory**（换行格式敏感）；权威不变量是序列级 SHA-256（协议 `sequence_sha256`），脚本永远断言后者。
- GSE349290 序列重建需 1,203 次 GRCh38 efetch（参考基因组，非研究 RAW），本任务未执行；脚本给出 URL 模板与 1-nt 探针。
- RBM20 raw 分数表在远端（本地快照仅含参考 fasta + derived）；其 6 个 raw 哈希由远端只读 sha256sum 证据覆盖，audit-local 对快照为部分覆盖（run_all 中如实标记 skipped/remote-verified）。
- 许可如实记录：三个 GEO 表面**无显式数据许可声明**，未冒称 CC0；RAD51D 文章 CC BY-NC-ND 4.0 的非商业限制已写明。
- conda export 用 `--no-builds`（任务指定）：conda 包不钉 build 号，跨渠道重建可能有差异；pip freeze 的 120 个精确版本（含 torch cu128 wheel）是主要可复现层。
- 本包不创建新评价协议、不触碰任何冻结协议内容（四问纪律适用于评价协议；本包为数据/环境工件，冻结协议 SHA 全部原样引用）。

**遗留（交主会话）**：

1. **Git 收录**：本地工作目录非 git 仓库；`scripts/data_download/`、`DATA_AVAILABILITY.md`、`deliverables/reports/docs/reproducibility/` 需由主会话在远端仓库 `paper23-gates-v1` 分支 add+commit（只 add 本包新文件、不 push，纪律不变）。远端仓库本任务全程只读，终检 HEAD `54420bb` 工作树干净（中途一次 porcelain 计数 11 的瞬态观察来自并行会话活动，终检为 0，非本任务改动）。
2. **release index v12 刷新**时收录本包（交接已列 16 项不一致，本包新增文件不在旧索引内）。
3. **论文并入**：`DATA_AVAILABILITY.md` 由主会话按 venue 模板并入正文/附录；ESM2 权重 HF 缓存坑（refs/main 修复）已在交接 §6，本包不重复处理。
4. 远端 `/tmp/repro_aplus_export_20261201` 临时导出目录已清理。
