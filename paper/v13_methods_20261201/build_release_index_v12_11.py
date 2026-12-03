#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_11.json (2026-12-03 prior-art V2.8 release).

Supersedes release_index_v12_10.json (v12-v12.10 kept as history). Changes:
- re-hash all current diverge measured against v12.10: paper V2.8 md/pdf
  (prior-art novelty audit implementation: §1.1 rewrite + six related-work
  blocks + deltas appendix pointer, 64 added references [30]--[93], naming
  disambiguation, functional-regret distinction, one agent systems-outlook
  sentence; zero scientific-number changes), the retained verification JSONs
  (4578 checks re-run via v28_legacy byte-exact revert, 0 failures), the five
  adapted retained verifier scripts + renderer (compressed reference layout),
  the rebuilt NeurIPS package (96-entry references.tex/bib, convert/verify,
  tex bodies incl. full §1.1 + Section R in Appendix A, main/supplementary
  PDFs, README, verification JSONs, build logs), the five checklist/statement
  files (V2.8 SHA pins + release v12.11), verify_neurips_checklist.py (V2.8
  pins), the refreshed NEURIPS_CHECKLIST_VERIFICATION JSONs (529 x 3) and
  HANDOVER_20261201.md (R9);
- add the V2.8 prior-art batch artifacts: pre-V2.8 snapshot, v28_legacy helper,
  V2.8 supplemental verifier + 3 round JSONs, NeurIPS reference generator,
  Related-Work Deltas Appendix, the five prior-art audit reports (main + A/B/C
  + gap sweep), apply_v28_pins.py, HANDOVER R9 verification (script + 3 JSONs),
  the v12.10 release lineage, the v12.11 builder/verifier and the Chinese
  release report PAPER_V2_8_PRIOR_ART_20261203.md.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_11.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_10 as v1210

ROOT = v1210.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v1210.files, v1210.glob, v1210.sha256

MANIFEST = list(v1210.MANIFEST)
PKG = f"{D}/paper/neurips_submission_20261201"


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v1210.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.md": "论文 V2.2 文件（V2.8 先验工作批次定稿：§1.1 未引证句诚实改写 + 六 related-work 块 + delta 附录指针、64 条补引 [30]–[93]（在投注明 OpenReview URL + under review/concurrent）、RGS/CTC-Gate 命名消歧、functional regret 术语区分、agent 一句 systems outlook；科学数字零改动；md SHA 3e98b484…）",
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf": "论文 PDF（V2.8 重渲染：10 页、References 标题第 9 页、主文≤9、右缘溢出 0；正文 5.7pt 不变，行高因子 0.965/段距 0.0005/参考文献 5.3pt 压缩以容纳 93 条文献；pdf SHA eb459b10…）",
    f"{S}/paper_v22_staging/render_v22_pdf.py": "preprint 渲染器（V2.8 版式适配：行高因子 0.98→0.965、段距 0.0008→0.0005、参考文献 8.2pt→5.3pt/wrap 150/gap 0.0005；正文 wrap 138 与字号 5.7pt 不变，断行守卫不受影响）",
    f"{S}/paper_v22_staging/verify_paper_v22.py": "原 V2.2 核验（V2.8 受控适配：references 守卫经 v28_legacy 回退 [30]–[93] 后比对、MD_LEGACY 链式回退；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v23_supplement.py": "V2.3 补充核验（V2.8 受控适配：references/caption 守卫经 v28_legacy+v27_legacy 回退比对；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v24_supplement.py": "V2.4 补充核验（V2.8 受控适配：同 v23；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v26_supplement.py": "V2.6 补充核验（V2.8 受控适配：references/caption/纯插入重构守卫经链式回退比对、插入内容索引改 MD_LEGACY；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v27_supplement.py": "V2.7 补充核验（V2.8 受控适配：纯编辑/节字节/计数守卫经 v28_legacy 回退比对；检查数不变）",
    f"{PKG}/main.pdf": "NeurIPS 主 PDF（V2.8 重建：主文 9 页/References 10–15/附录 A 16–48 含 §1.1 全文 + Section R 逐篇 delta，共 48 页；0 overfull/0 缺字）",
    f"{PKG}/README.md": "包说明（V2.8：md SHA pin 3e98b484…；96 条文献；§1.1 全文 + Section R 入附录 A；主文 9 页）",
    f"{PKG}/body_main.tex": "V2.8 主文体（convert.py 生成；§1.1 主文保留改写段+附录指针）",
    f"{PKG}/appendix_main.tex": "V2.8 附录 A 体（§1.1 全文六新块 + Section R Related-Work Deltas Appendix + V2.8 批次句入版本注记）",
    f"{PKG}/references.tex": "V2.8 文献表（96 条：[1]–[29] 原有 + [30]–[93] 先验工作补引（在投带 OpenReview URL + under review/concurrent）+ GABO/T3PO/mRNAutilus 重编号 [94]–[96]）",
    f"{PKG}/references.bib": "V2.8 BibTeX 镜像（同 96 条）",
    f"{PKG}/_work/convert.py": "md→LaTeX 转换器（V2.8 适配：CITE_KEYS 30–96、§1.1 全文移附录 A、Section R delta 附录收录、UNI_TEXT 补 γ/λ）",
    f"{PKG}/_work/verify.py": "NeurIPS 包三轮核验脚本（PAPER_SHA pin 3e98b484…；文献标签 1–96；16 项×3）",
    f"{PKG}/_work/build_main.log": "V2.8 重编译日志（0 overfull/0 缺字）",
    f"{PKG}/NEURIPS_PAPER_CHECKLIST.md": "NeurIPS checklist 16 项（2026-12-03 V2.8 刷新：新 SHA pin + release v12.11；科学数字不动）",
    f"{PKG}/ETHICS_STATEMENT.md": "伦理声明（2026-12-03 V2.8 刷新：批次/SHA pin/核验计数；其余不动）",
    f"{PKG}/BROADER_IMPACT_STATEMENT.md": "broader impact（2026-12-03 V2.8 刷新：批次；双数字限定保留）",
    f"{PKG}/REPRODUCIBILITY_STATEMENT.md": "可复现声明（2026-12-03 V2.8 刷新：新 md SHA pin + release v12.11 + V2.8 核验计数；lineage 数字保留）",
    f"{PKG}/SUBMISSION_METADATA.md": "投稿元数据占位表（2026-12-03 V2.8 刷新：新 md/pdf SHA pin + release v12.11；作者等占位不变）",
    f"{S}/neurips_checklist_staging/verify_neurips_checklist.py": "checklist 三轮核验脚本（2026-12-03 V2.8 适配：论文 SHA pin 3e98b484…/eb459b10…、release 引用 v12.10→v12.11、auth 源补 V2.8 报告/核验 JSON；检查数 529 不变）",
    "HANDOVER_20261201.md": "交接文档 R9（2026-12-03 原地更新：先验工作 novelty 审计落地、论文 V2.8、NeurIPS V2.8 重建、release v12.11；图 v14/PPT v4 展示口径不变）",
})
for _p in glob(f"{D}/reports/docs", "NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "checklist 三轮核验结果 JSON（2026-12-03 对 V2.8 稿重跑刷新：282+65+182=529 项 0 失败，复跑逐字节一致）"
for _p in glob(f"{PKG}/verification", "verification_round*.json"):
    SOURCE_OVERRIDES[_p] = "NeurIPS 包三轮核验（V2.8 重建后重跑：16 项×3，0 失败；PAPER_SHA 3e98b484…；96 条文献；v14 五图字节一致）"
for _base, _desc in [
    ("PAPER_V2_2_VERIFICATION_20261201", "原 V2.2 核验 JSON（V2.8 稿重跑刷新：434+584+560=1578 项 0 失败）"),
    ("PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201", "MBO 补充核验 JSON（V2.8 稿重跑刷新：53+37+41=131 项 0 失败）"),
    ("PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201", "V2.3 补充核验 JSON（V2.8 稿重跑刷新：97+254+118=469 项 0 失败）"),
    ("PAPER_V2_4_SUPPLEMENT_VERIFICATION_20261201", "V2.4 补充核验 JSON（V2.8 稿重跑刷新：254+512+136=902 项 0 失败）"),
    ("PAPER_V2_5_SUPPLEMENT_VERIFICATION_20261202", "V2.5 补充核验 JSON（V2.8 稿重跑刷新：170+544+107=821 项 0 失败）"),
    ("PAPER_V2_6_SUPPLEMENT_VERIFICATION_20261202", "V2.6 补充核验 JSON（V2.8 稿重跑刷新：174+171+79=424 项 0 失败）"),
    ("PAPER_V2_7_SUPPLEMENT_VERIFICATION_20261203", "V2.7 补充核验 JSON（V2.8 稿经 v28_legacy 回退重跑刷新：128+69+56=253 项 0 失败）"),
]:
    for _p in glob(f"{D}/reports/docs", f"{_base}_ROUND*.json"):
        SOURCE_OVERRIDES[_p] = _desc

# --- V2.8 prior-art batch ----------------------------------------------------------------
add("paper_v2_8", files(
    f"{S}/paper_v22_staging/paper_pre_v2_8_snapshot.md",
    f"{S}/paper_v22_staging/v28_legacy.py",
    f"{S}/paper_v22_staging/verify_paper_v28_supplement.py",
    f"{S}/paper_v22_staging/gen_neurips_refs_v28.py",
    f"{D}/paper/RELATED_WORK_DELTAS_APPENDIX_20261203.md",
), "V2.8 先验工作批次（pre-V2.8 冻结快照 SHA 2c8d75ae… + 字节精确回退助手 + 补充三轮核验脚本 + NeurIPS 64 条文献生成器 + Related-Work Deltas Appendix R1–R7 逐篇 delta/引用状态纪律）")
add("paper_v2_8", sorted(glob(f"{D}/reports/docs", "PAPER_V2_8_SUPPLEMENT_VERIFICATION_20261203_ROUND*.json")),
    "V2.8 补充三轮核验结果 JSON（引证闭合/补引题录↔审计报告/措辞红线/命名消歧/数字零改动/三路径哈希/PDF 版式/保留 4578 项）")

# --- prior-art audit reports (inputs of this batch, first indexed here) -------------------
add("prior_art_audit", files(
    f"{D}/reports/docs/PRIOR_ART_NOVELTY_AUDIT_20261203.md",
    f"{D}/reports/docs/PRIOR_ART_NOVELTY_AUDIT_A_AGENT_20261203.md",
    f"{D}/reports/docs/PRIOR_ART_NOVELTY_AUDIT_B_AGENT_20261203.md",
    f"{D}/reports/docs/PRIOR_ART_NOVELTY_AUDIT_C_AGENT_20261203.md",
    f"{D}/reports/docs/PRIOR_ART_GAP_SWEEP_20261203.md",
), "先验工作 novelty 审计（A/B/C 三册 + 合并主报告 §9 修改清单 + 遗漏渠道补扫 8 篇新 P1；V2.8 的权威输入，首次收录）")

# --- HANDOVER R9 verification --------------------------------------------------------------
add("handover_r9", files(
    f"{S}/handover_staging/verify_handover_r9.py",
), "HANDOVER R9 数字复核脚本（三轮：声明值↔冻结件/独立重算/三路径哈希+披露守卫+索引一致性）")
add("handover_r9", sorted(glob(f"{D}/reports/docs", "HANDOVER_R9_VERIFICATION_20261203_ROUND*.json")),
    "HANDOVER R9 三轮复核结果 JSON（确定性输出，复跑逐字节一致）")

# --- v12.10 release lineage -----------------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_10.json",
    f"{D}/paper/release_index_v12_10_verification.json",
), "v12.10 历史索引/核验（图统一 v14 + 论文 V2.7 + PPT v4 批次 1189 产物；V2.8 先验工作批次未收录触发本次 v12.11）")

# --- v12.11 report + scripts -----------------------------------------------------------------
add("prior_art_v12_11", files(
    f"{D}/reports/docs/PAPER_V2_8_PRIOR_ART_20261203.md",
    f"{D}/paper/build_release_index_v12_11.py",
    f"{D}/paper/verify_release_index_v12_11.py",
    f"{S}/neurips_checklist_staging/apply_v28_pins.py",
), "论文 V2.8 先验工作批次 + NeurIPS V2.8 重建 + release v12.11 中文报告与构建/核验/pin 脚本（本批次）")

REVISIONS = dict(v1210.REVISIONS)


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
        "release": "proxy_function_gap_v12_11_prior_art_v28",
        "release_date": "2026-12-03",
        "supersedes": "deliverables/paper/release_index_v12_10.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.10 全部 1189 项产物重哈希（合法 diverge 修复：论文 V2.8 md/pdf、21 个保留核验 JSON 重跑、5 个受控适配核验脚本 + 渲染器版式、NeurIPS 包 V2.8 重建（96 条文献/convert/verify/tex/PDF/README/核验/_work）、checklist/声明 5 件 V2.8 刷新、verify_neurips_checklist.py V2.8 pin、NEURIPS_CHECKLIST_VERIFICATION 三轮 JSON、HANDOVER R9）+ 本轮新增（V2.8 快照/回退助手/补充核验脚本+3 JSON/文献生成器/delta 附录、先验工作审计 5 报告首次收录、HANDOVER R9 核验脚本+3 JSON、v12.10 lineage 2 件、v12.11 构建/核验/pin 脚本+中文报告）；科学数字零改动（论文数字以 V2.8 md 3e98b484… 为权威，与 V2.7 2c8d75ae… 仅 related work/补引/命名/措辞差异，全部表格与冻结数字逐字一致）；图 v14/v13 与 PPT v4/v3 字节未动作历史/展示口径；staging 重型 npz/原始数据/派生帧不收录",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_11.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()