#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_9.json (2026-12-02 NeurIPS V2.6 release).

Supersedes release_index_v12_8.json (v12-v12.8 kept as history). Changes:
- re-hash all current diverge measured against v12.8: NeurIPS submission
  package rebuilt from the V2.6 manuscript (main/supplementary tex+pdf,
  generated bodies, README, verification JSONs, _work converter/verifier/logs;
  new Sections 3.5e/3.2f relocated to Appendix A with main-text pointers;
  all four figures now in Appendix A), the five checklist/statement files
  (V2.6 SHA pins + 18th-surface / GB1 negative-result wording),
  verify_neurips_checklist.py (V2.6 pins + release reference v12.9) and the
  refreshed NEURIPS_CHECKLIST_VERIFICATION JSONs (529 checks x 3);
- add the v12.8 release lineage, the v12.9 builder/verifier and the Chinese
  release report NEURIPS_V2_6_RELEASE_V12_9_20261202.md.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_9.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_8 as v128

ROOT = v128.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v128.files, v128.glob, v128.sha256

MANIFEST = list(v128.MANIFEST)
PKG = f"{D}/paper/neurips_submission_20261201"


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v128.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    f"{PKG}/main.tex": "NeurIPS 主工程（V2.6 重建：官方 neurips_2025.sty 投稿模式；主文 9 页+References+附录 A）",
    f"{PKG}/main.pdf": "NeurIPS 主 PDF（V2.6 重建：主文 9 页/References 10–11/附录 A 12–32，共 32 页；0 溢出；新 §3.5e/§3.2f 全文入附录+主文逐字数字指针；四图均入附录 A）",
    f"{PKG}/supplementary.tex": "NeurIPS supplementary 工程（CTC 定理附录 §§1–13 含 §11b/§12b + Data Availability）",
    f"{PKG}/supplementary.pdf": "NeurIPS supplementary PDF（23 页；V2.6 重建重编译）",
    f"{PKG}/README.md": "包说明（V2.6：md SHA pin 90b622bc…；主文 9 页/附录 12–32；§3.5e/§3.2f 分流清单；四图附录）",
    f"{PKG}/body_main.tex": "V2.6 主文体（convert.py 生成；§3.5e/§3.2f 指针+指针合并压缩）",
    f"{PKG}/appendix_main.tex": "V2.6 附录 A 体（§3.5e analysis-prospective 面全文+表、§3.2f GB1 重复校准负结果全文、V2.6 Limitations 新段等逐字分流）",
    f"{PKG}/_work/convert.py": "md→LaTeX 转换器（V2.6 适配：§3.5e/§3.2f 分流、指针精简合并、宽表阈值 6 列、Fig3 移附录）",
    f"{PKG}/_work/verify.py": "NeurIPS 包三轮核验脚本（PAPER_SHA pin 90b622bc…；V2.6 headline 字符串扩充；16 项×3）",
    f"{PKG}/_work/build_main.log": "V2.6 重编译日志（0 overfull/0 缺字）",
    f"{PKG}/_work/build_supp.log": "V2.6 supplementary 重编译日志（0 overfull/0 缺字）",
    f"{PKG}/NEURIPS_PAPER_CHECKLIST.md": "NeurIPS checklist 16 项（2026-12-02 V2.6 刷新：第 18 面 analysis-prospective + GB1 重复校准负结果 + 新 SHA pin + release v12.9；科学数字不动）",
    f"{PKG}/ETHICS_STATEMENT.md": "伦理声明（2026-12-02 V2.6 刷新：批次/SHA pin + analysis-prospective≠publication-prospective 披露；其余不动）",
    f"{PKG}/BROADER_IMPACT_STATEMENT.md": "broader impact（2026-12-02 V2.6 刷新：第 18 面 refusal-plus-fallback 第二复现 + GB1 修复证伪；双数字限定保留）",
    f"{PKG}/REPRODUCIBILITY_STATEMENT.md": "可复现声明（2026-12-02 V2.6 刷新：新 md SHA pin + 5.7pt 版式口径 + release v12.9 + V2.6 核验计数 4325；lineage 数字保留）",
    f"{PKG}/SUBMISSION_METADATA.md": "投稿元数据占位表（2026-12-02 V2.6 刷新：新 md/pdf SHA pin + 5.7pt + release v12.9；作者等占位不变）",
    f"{S}/neurips_checklist_staging/verify_neurips_checklist.py": "checklist 三轮核验脚本（2026-12-02 V2.6 适配：论文 SHA pin 90b622bc…/d878cc43…、release 引用 v12.7→v12.9、auth 源补 V2.6 报告/prospective/GB1 staging；检查数 529 不变）",
})
for _p in glob(f"{D}/reports/docs", "NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "checklist 三轮核验结果 JSON（2026-12-02 对 V2.6 稿重跑刷新：282+65+182=529 项 0 失败，复跑逐字节一致）"
for _p in glob(f"{PKG}/verification", "verification_round*.json"):
    SOURCE_OVERRIDES[_p] = "NeurIPS 包三轮核验（V2.6 重建后重跑：16 项×3，0 失败；PAPER_SHA 90b622bc…；复跑逐字节一致）"

# --- v12.8 release lineage -----------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_8.json",
    f"{D}/paper/release_index_v12_8_verification.json",
), "v12.8 历史索引/核验（V2.6 论文+HANDOVER R7+PPT v3 批次 1016 产物；构建/核验脚本已在 v12.8 manifest 内；NeurIPS 包/checklist V2.6 刷新 diverge 触发本次 v12.9）")

# --- v12.9 NeurIPS V2.6 release report + scripts --------------------------------------
add("neurips_v2_6_v12_9", files(
    f"{D}/reports/docs/NEURIPS_V2_6_RELEASE_V12_9_20261202.md",
    f"{D}/paper/build_release_index_v12_9.py",
    f"{D}/paper/verify_release_index_v12_9.py",
), "NeurIPS 包 V2.6 重建 + checklist/声明 V2.6 刷新 + release v12.9 中文报告与构建/核验脚本（本批次）")

REVISIONS = dict(v128.REVISIONS)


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
        "release": "proxy_function_gap_v12_9_neurips_v2_6",
        "release_date": "2026-12-02",
        "supersedes": "deliverables/paper/release_index_v12_8.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.8 全部 1016 项产物（NeurIPS 包 V2.6 重建 diverge 已按当前内容重哈希：main/supplementary tex+pdf、生成体、README、verification JSON×3、_work 脚本/日志；checklist/声明 5 件 V2.6 刷新；verify_neurips_checklist.py V2.6 pin；NEURIPS_CHECKLIST_VERIFICATION 三轮 JSON 刷新）+ 本轮新增（v12.8 lineage 索引/核验 2 件、v12.9 构建/核验脚本、NEURIPS_V2_6_RELEASE_V12_9 中文报告）；科学数字零改动（论文数字以 V2.6 md 90b622bc… 为权威）；旧版索引/deck/图作历史保留；staging 重型 npz/原始数据/派生帧不收录",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_9.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()