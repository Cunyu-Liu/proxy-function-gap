#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_5.json (2026-12-01 checklist refresh).

Supersedes release_index_v12_4.json (v12–v12.4 kept as history). Changes:
- re-hash all current diverge: NeurIPS checklist/statement refresh (4 files:
  "alignment pending" wording -> aligned 2026-12-01 RAD51D CC BY-NC-ND 4.0,
  paper md/pdf SHA pins updated), verify_neurips_checklist.py sha pins +
  release reference v12.3 -> v12.5, refreshed NEURIPS_CHECKLIST_VERIFICATION
  JSONs (529 checks x 3, 0 failures), HANDOVER §4 wrap-width/line-height
  caliber corrected to measured values + R5 addendum;
- add the checklist-refresh report and v12.4 release lineage.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_5.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_4 as v124

ROOT = v124.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v124.files, v124.glob, v124.sha256

MANIFEST = list(v124.MANIFEST)
PKG = f"{D}/paper/neurips_submission_20261201"


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v124.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    "HANDOVER_20261201.md":
        "终版 R3 交接 + R4/R5 增补（2026-12-01：RAD51D 许可对齐与新 SHA；§4/§5 版式口径实测更正 7.0pt/wrap 128 字符/行高因子 1.06；checklist 刷新记录）",
    f"{PKG}/NEURIPS_PAPER_CHECKLIST.md":
        "NeurIPS checklist 16 项回答（2026-12-01 刷新：许可对齐已完成措辞 + 论文新 SHA pin；科学数字不动）",
    f"{PKG}/ETHICS_STATEMENT.md":
        "伦理声明（2026-12-01 刷新：许可对齐已完成措辞；其余不动）",
    f"{PKG}/REPRODUCIBILITY_STATEMENT.md":
        "可复现声明（2026-12-01 刷新：论文新 md SHA pin；其余不动）",
    f"{PKG}/SUBMISSION_METADATA.md":
        "投稿元数据占位表（2026-12-01 刷新：许可对齐已完成措辞 + 论文新 md/pdf SHA pin；作者等占位不变）",
    f"{S}/neurips_checklist_staging/verify_neurips_checklist.py":
        "checklist 三轮核验脚本（2026-12-01 适配：论文 SHA pin 更新、release 引用 v12.3→v12.5；检查数 529 不变）",
})

# --- checklist refresh report -----------------------------------------------------
add("checklist_refresh_v12_5", files(
    f"{D}/reports/docs/CHECKLIST_REFRESH_V12_5_20261201.md",
), "checklist/声明包许可措辞与 SHA pin 刷新 + 版式口径实测更正 + release v12.5 中文报告（本批次）")

# --- v12.4 release lineage -----------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_4.json",
    f"{D}/paper/release_index_v12_4_verification.json",
    f"{D}/paper/build_release_index_v12_4.py",
    f"{D}/paper/verify_release_index_v12_4.py",
), "v12.4 历史索引/核验/脚本（796 产物；checklist 刷新与 HANDOVER 口径更正触发本次 v12.5 刷新；v12.4 报告见 consistency_fix_v12_4 类）")

REVISIONS = dict(v124.REVISIONS)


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
        "release": "proxy_function_gap_v12_5_checklist_refresh",
        "release_date": "2026-12-01",
        "supersedes": "deliverables/paper/release_index_v12_4.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.4 全部产物（checklist/声明 4 件许可措辞与 SHA pin 刷新、核验脚本适配、NEURIPS_CHECKLIST_VERIFICATION JSON 重跑、HANDOVER §4 行宽/行距实测口径更正引发的 diverge 已按当前内容重哈希；科学数字零改动）+ 本轮新增（CHECKLIST_REFRESH 报告、v12.4 lineage）；旧版索引作历史保留；staging 重型 npz/原始数据/派生帧不收录（summary 级为准）",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_5.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()
