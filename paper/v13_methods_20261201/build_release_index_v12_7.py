#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_7.json (2026-12-02 NeurIPS V2.5 release).

Supersedes release_index_v12_6.json (v12-v12.6 kept as history). Changes:
- re-hash all current diverge measured against v12.6: NeurIPS submission
  package rebuilt from the V2.5 manuscript (main/supplementary tex+pdf,
  generated bodies, references [15] license, README, figures/Figure1 synced
  to v13.3, verification JSONs, _work converter/verifier/logs), the five
  checklist/statement files (V2.5 SHA pins + dual-number headline wording),
  verify_neurips_checklist.py (V2.5 pins + release reference v12.7) and the
  refreshed NEURIPS_CHECKLIST_VERIFICATION JSONs (529 checks x 3);
- add the v12.6 release lineage, the v12.7 builder/verifier and the Chinese
  release report NEURIPS_V2_5_RELEASE_V12_7_20261202.md.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_7.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_6 as v126

ROOT = v126.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v126.files, v126.glob, v126.sha256

MANIFEST = list(v126.MANIFEST)
PKG = f"{D}/paper/neurips_submission_20261201"


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v126.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    f"{PKG}/main.tex": "NeurIPS 主工程（V2.5 重建：官方 neurips_2025.sty 投稿模式；主文 9 页+References+附录 A）",
    f"{PKG}/main.pdf": "NeurIPS 主 PDF（V2.5 重建：主文 9 页/References 10–11/附录 A 12–29，共 29 页；0 溢出；§3.1c 强基线表入附录+主文双数字指针；Fig1 同步 v13.3）",
    f"{PKG}/supplementary.tex": "NeurIPS supplementary 工程（CTC 定理附录 §§1–13 含 §11b/§12b + Data Availability）",
    f"{PKG}/supplementary.pdf": "NeurIPS supplementary PDF（23 页；V2.5 重建重编译）",
    f"{PKG}/references.tex": "thebibliography [1]–[32]（[15] 许可对齐 V2.5 CC BY-NC-ND 4.0；GABO/T3PO/mRNAutilus 正式引用）",
    f"{PKG}/references.bib": "BibTeX 镜像 32 条（[15] 许可对齐 V2.5）",
    f"{PKG}/README.md": "包说明（V2.5：md SHA pin 66f2846a…；主文 9 页/附录 12–29；Fig1 v13.3；§3.1c 分流清单）",
    f"{PKG}/body_main.tex": "V2.5 主文体（convert.py 生成；双数字 headline/§3.1c 指针/定理非形式陈述）",
    f"{PKG}/appendix_main.tex": "V2.5 附录 A 体（§3.1c 强基线表全文+§2.5 定理全文+V2.5 Limitations 新段等逐字分流）",
    f"{PKG}/_work/convert.py": "md→LaTeX 转换器（V2.5 适配：§3.1c 分流、≡ 映射、定理非形式陈述、指针精简）",
    f"{PKG}/_work/verify.py": "NeurIPS 包三轮核验脚本（PAPER_SHA pin 66f2846a…；V2.5 headline 字符串扩充；16 项×3）",
    f"{PKG}/_work/build_main.log": "V2.5 重编译日志（0 overfull/0 缺字）",
    f"{PKG}/_work/build_supp.log": "V2.5 supplementary 重编译日志（0 overfull/0 缺字）",
    f"{PKG}/figures/Figure1_rgs_v3_multisurface.pdf": "包内 Figure1（v13.3 逐字节副本，面板 d 双数字；verify.py R3 守卫）",
    f"{PKG}/NEURIPS_PAPER_CHECKLIST.md": "NeurIPS checklist 16 项（2026-12-02 V2.5 刷新：双数字 headline+vs RandomN 限定+强基线事实+新 SHA pin+release v12.7；科学数字不动）",
    f"{PKG}/ETHICS_STATEMENT.md": "伦理声明（2026-12-02 V2.5 刷新：批次/SHA pin+强基线 P1 未达成披露；其余不动）",
    f"{PKG}/BROADER_IMPACT_STATEMENT.md": "broader impact（2026-12-02 V2.5 刷新：12/12 加 vs RandomN 限定+7/12 实质+GB1 代价/结构性 0/12；其余不动）",
    f"{PKG}/REPRODUCIBILITY_STATEMENT.md": "可复现声明（2026-12-02 V2.5 刷新：新 md SHA pin+6.2pt 版式口径+release v12.7+V2.5 核验计数；v12.3 lineage 数字保留）",
    f"{PKG}/SUBMISSION_METADATA.md": "投稿元数据占位表（2026-12-02 V2.5 刷新：新 md/pdf SHA pin+6.2pt+release v12.7+包内 NeurIPS PDF 已就绪；作者等占位不变）",
    f"{S}/neurips_checklist_staging/verify_neurips_checklist.py": "checklist 三轮核验脚本（2026-12-02 V2.5 适配：论文 SHA pin 66f2846a…/6f0d6e63…、release 引用 v12.5→v12.7、auth 源补 V2.5 报告/gate_increment；检查数 529 不变）",
})
for _p in glob(f"{D}/reports/docs", "NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "checklist 三轮核验结果 JSON（2026-12-02 对 V2.5 稿重跑刷新：282+65+182=529 项 0 失败，复跑逐字节一致）"
for _p in glob(f"{PKG}/verification", "verification_round*.json"):
    SOURCE_OVERRIDES[_p] = "NeurIPS 包三轮核验（V2.5 重建后重跑：16 项×3，0 失败；PAPER_SHA 66f2846a…；复跑逐字节一致）"

# --- v12.6 release lineage -----------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_6.json",
    f"{D}/paper/release_index_v12_6_verification.json",
    f"{D}/paper/build_release_index_v12_6.py",
    f"{D}/paper/verify_release_index_v12_6.py",
), "v12.6 历史索引/核验/脚本（叙事修正批次；NeurIPS 包/checklist V2.5 刷新 diverge 触发本次 v12.7）")

# --- v12.7 NeurIPS V2.5 release report + scripts --------------------------------------
add("neurips_v2_5_v12_7", files(
    f"{D}/reports/docs/NEURIPS_V2_5_RELEASE_V12_7_20261202.md",
    f"{D}/paper/build_release_index_v12_7.py",
    f"{D}/paper/verify_release_index_v12_7.py",
), "NeurIPS 包 V2.5 重建 + checklist/声明 V2.5 刷新 + release v12.7 中文报告与构建/核验脚本（本批次）")

REVISIONS = dict(v126.REVISIONS)


def main():
    seen = set()
    artifacts = []
    for category, rel, source in MANIFEST:
        if rel in seen:
            raise SystemExit(f"duplicate manifest entry: {rel}")
        seen.add(rel)
        p = os.path.join(ROOT, rel)
        if not os.path.isfile(p):
            raise SystemExit(f"missing file: {rel}")
        entry = {
            "path": rel,
            "category": category,
            "sha256": sha256(p),
            "bytes": os.path.getsize(p),
            "source": SOURCE_OVERRIDES.get(rel, source),
        }
        if rel in REVISIONS:
            entry["revision_20261201"] = REVISIONS[rel]
        artifacts.append(entry)
    artifacts.sort(key=lambda e: (e["category"], e["path"]))
    index = {
        "release": "proxy_function_gap_v12_7_neurips_v2_5",
        "release_date": "2026-12-02",
        "supersedes": "deliverables/paper/release_index_v12_6.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.6 全部产物（NeurIPS 包 V2.5 重建 diverge 已按当前内容重哈希：main/supplementary tex+pdf、生成体、references、README、figures/Figure1 v13.3、verification JSON、_work 脚本/日志；checklist/声明 5 件 V2.5 刷新；verify_neurips_checklist.py V2.5 pin；NEURIPS_CHECKLIST_VERIFICATION 三轮 JSON 刷新）+ 本轮新增（v12.6 lineage、v12.7 构建/核验脚本、NEURIPS_V2_5_RELEASE_V12_7 中文报告）；科学数字零改动（论文数字以 V2.5 md 66f2846a… 为权威）；旧版索引/deck/图作历史保留；staging 重型 npz/原始数据/派生帧不收录",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_7.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()