#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_10.json (2026-12-03 figure-unification release).

Supersedes release_index_v12_9.json (v12-v12.9 kept as history). Changes:
- re-hash all current diverge measured against v12.9: paper V2.7 md/pdf
  (figure captions/pointers v13 -> v14 house style, Figure 5 caption added,
  zero numeric changes), the 18 retained paper verification JSONs (4325
  checks re-run, 0 failures), the four adapted retained verifier scripts
  (v27_legacy caption-revert helper), the rebuilt NeurIPS package (v14
  figure copies incl. new Figure5, convert/verify, tex bodies, main/
  supplementary PDFs, README, verification JSONs, build logs), the five
  checklist/statement files (V2.7 SHA pins + v14 figure pointers),
  verify_neurips_checklist.py (V2.7 pins + release reference v12.10), the
  refreshed NEURIPS_CHECKLIST_VERIFICATION JSONs (529 checks x 3) and
  HANDOVER_20261201.md (R8);
- add the full v14 figure set (5 figures x 4 formats + style/build/verify
  scripts + plot data + source/figure manifests + FIGURES_V14 report),
  slide_group_v4 / slide_full_v4 figure directories, both PPT v4 decks with
  build/verify scripts, verification JSONs and render evidence, the two
  deck v4 reports, the V2.7 supplemental verification (script + snapshot +
  helper + 3 round JSONs), HANDOVER R8 verification (script + 3 round JSONs),
  the v12.9 release lineage, the v12.10 builder/verifier and the Chinese
  release report FIGURE_UNIFY_V14_RELEASE_V12_10_20261203.md.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_10.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_9 as v129

ROOT = v129.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v129.files, v129.glob, v129.sha256

MANIFEST = list(v129.MANIFEST)
PKG = f"{D}/paper/neurips_submission_20261201"


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v129.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.md": "论文 V2.2 文件（V2.7 图统一批次定稿：§7 五图 caption 切 v14 house style + Figure5 caption 新增 + §6 v14 manifest 指针 + 头部 V2.7 批次句；科学数字零改动；md SHA 2c8d75ae…）",
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf": "论文 PDF（V2.7 重渲染：10 页、References/五图 caption 第 9 页、主文≤9、右缘溢出 0；5.7pt 压缩 preprint 版式不变；pdf SHA 4b2371cc…）",
    f"{S}/paper_v22_staging/verify_paper_v22.py": "原 V2.2 核验（V2.7 受控适配：图路径检查钉 v14、fig3 eTIS 面板字母 d→e、caption 守卫经 v27_legacy 回退图注块后比对；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v23_supplement.py": "V2.3 补充核验（V2.7 受控适配：caption 守卫经 v27_legacy 回退比对；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v24_supplement.py": "V2.4 补充核验（V2.7 受控适配：caption 守卫经 v27_legacy 回退比对；检查数不变）",
    f"{S}/paper_v22_staging/verify_paper_v26_supplement.py": "V2.6 补充核验（V2.7 受控适配：caption 守卫与纯插入重构守卫经 v27_legacy 回退比对；检查数不变）",
    f"{PKG}/main.pdf": "NeurIPS 主 PDF（V2.7 重建：主文 9 页/References 第 10 页起/附录 A 含 v14 五图，共 34 页；0 overfull）",
    f"{PKG}/supplementary.pdf": "NeurIPS supplementary PDF（23 页；V2.7 重建重编译）",
    f"{PKG}/README.md": "包说明（V2.7：md SHA pin 2c8d75ae…；v14 五图附录 A；主文 9 页）",
    f"{PKG}/body_main.tex": "V2.7 主文体（convert.py 生成；Figures 1--5 指针）",
    f"{PKG}/appendix_main.tex": "V2.7 附录 A 体（§7 五图 v14 caption + Figure5 森林图；V2.7 批次句入版本注记）",
    f"{PKG}/_work/convert.py": "md→LaTeX 转换器（V2.7 适配：五图 caption 同步 v14 面板结构、Figure5 入附录、附录标题 Figures 1-5）",
    f"{PKG}/_work/verify.py": "NeurIPS 包三轮核验脚本（PAPER_SHA pin 2c8d75ae…；FIGSRC v14；五图嵌入/字节一致检查；16 项×3）",
    f"{PKG}/_work/build_main.log": "V2.7 重编译日志（0 overfull）",
    f"{PKG}/_work/build_supp.log": "V2.7 supplementary 重编译日志（0 overfull）",
    f"{PKG}/NEURIPS_PAPER_CHECKLIST.md": "NeurIPS checklist 16 项（2026-12-03 V2.7 刷新：新 SHA pin + v14 图指针 + release v12.10；科学数字不动）",
    f"{PKG}/ETHICS_STATEMENT.md": "伦理声明（2026-12-03 V2.7 刷新：批次/SHA pin；其余不动）",
    f"{PKG}/BROADER_IMPACT_STATEMENT.md": "broader impact（2026-12-03 V2.7 刷新：批次/SHA pin；双数字限定保留）",
    f"{PKG}/REPRODUCIBILITY_STATEMENT.md": "可复现声明（2026-12-03 V2.7 刷新：新 md SHA pin + release v12.10 + V2.7 核验计数 4325+253；lineage 数字保留）",
    f"{PKG}/SUBMISSION_METADATA.md": "投稿元数据占位表（2026-12-03 V2.7 刷新：新 md/pdf SHA pin + v14 图 + release v12.10；作者等占位不变）",
    f"{S}/neurips_checklist_staging/verify_neurips_checklist.py": "checklist 三轮核验脚本（2026-12-03 V2.7 适配：论文 SHA pin 2c8d75ae…/4b2371cc…、release 引用 v12.9→v12.10、auth 源补 V2.7/v14 报告；检查数 529 不变）",
    "HANDOVER_20261201.md": "交接文档 R8（2026-12-03 原地更新：图统一 v14 house style 取代 Okabe-Ito、论文 V2.7、PPT v4 组会 12/导师 14 为展示口径、NeurIPS V2.7 重建、release v12.10）",
})
for _p in glob(f"{D}/reports/docs", "NEURIPS_CHECKLIST_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "checklist 三轮核验结果 JSON（2026-12-03 对 V2.7 稿重跑刷新：282+65+182=529 项 0 失败，复跑逐字节一致）"
for _p in glob(f"{PKG}/verification", "verification_round*.json"):
    SOURCE_OVERRIDES[_p] = "NeurIPS 包三轮核验（V2.7 重建后重跑：16 项×3，0 失败；PAPER_SHA 2c8d75ae…；v14 五图字节一致）"
for _p in glob(f"{D}/reports/docs", "PAPER_V2_2_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "原 V2.2 核验 JSON（V2.7 稿重跑刷新：434+584+560=1578 项 0 失败）"
for _p in glob(f"{D}/reports/docs", "PAPER_V2_2_MBO_SUPPLEMENT_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "MBO 补充核验 JSON（V2.7 稿重跑刷新：53+37+41=131 项 0 失败）"
for _p in glob(f"{D}/reports/docs", "PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "V2.3 补充核验 JSON（V2.7 稿重跑刷新：97+254+118=469 项 0 失败）"
for _p in glob(f"{D}/reports/docs", "PAPER_V2_4_SUPPLEMENT_VERIFICATION_20261201_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "V2.4 补充核验 JSON（V2.7 稿重跑刷新：254+512+136=902 项 0 失败）"
for _p in glob(f"{D}/reports/docs", "PAPER_V2_5_SUPPLEMENT_VERIFICATION_20261202_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "V2.5 补充核验 JSON（V2.7 稿重跑刷新：170+544+107=821 项 0 失败）"
for _p in glob(f"{D}/reports/docs", "PAPER_V2_6_SUPPLEMENT_VERIFICATION_20261202_ROUND*.json"):
    SOURCE_OVERRIDES[_p] = "V2.6 补充核验 JSON（V2.7 稿重跑刷新：174+171+79=424 项 0 失败）"

# --- v14 house-style figure set (2026-12-03) ------------------------------------------
add("figures_v14", sorted(glob(f"{D}/figures/v14", "*")),
    "主图 v14 house style 全套（5 图×4 格式 + style/build/verify 脚本 + plot data + source/figure manifest；837 项逐点 + 确定性重建 + 488 文本对象渲染审计；取代 Okabe-Ito 旧配色；v13 保留作历史）")
add("figures_v14", files(f"{D}/reports/docs/FIGURES_V14_20261203.md"),
    "v14 主图重做交付报告（house style 规范/参考图部件/逐图数字/三轮核验）")

# --- PPT v4 slide figure directories ---------------------------------------------------
add("slide_group_v4_figures", sorted(glob(f"{D}/figures/slide_group_v4_20261203", "*")),
    "组会 PPT v4 新画 12 图（每图 PNG+PDF+SVG 三件套 + manifest + 样板册；house style；冻结数字只读）")
add("slide_full_v4_figures", sorted(glob(f"{D}/figures/slide_full_v4_20261203", "*")),
    "导师 PPT v4 新画 14 图（每图三格式 + manifest + plot data + 样板册/4 样例对照；house style；S02/S09 示意散点图内标注）")

# --- PPT v4 decks + verification + render evidence -------------------------------------
add("ppt_v4", files(
    f"{D}/ppt/proxy_function_gap_group_meeting_v4_20261203.pptx",
    f"{D}/ppt/build_group_meeting_deck_v4_20261203.py",
    f"{D}/ppt/verify_group_meeting_deck_v4_round1_20261203.py",
    f"{D}/ppt/verify_group_meeting_deck_v4_round2_20261203.py",
    f"{D}/ppt/verify_group_meeting_deck_v4_round3_render_20261203.py",
    f"{D}/ppt/group_deck_v4_20261203_round1_verification.json",
    f"{D}/ppt/group_deck_v4_20261203_round2_verification.json",
    f"{D}/ppt/group_deck_v4_20261203_round3_render_verification.json",
    f"{D}/reports/docs/GROUP_DECK_V4_20261203.md",
), "组会 PPT v4（12 页，每页 1 大图 66.0%；228+398+230=856 项三轮校验 0 失败含渲染级；当前展示口径）")
add("ppt_v4", sorted(glob(f"{D}/ppt/group_deck_v4_render_20261203", "*")),
    "组会 v4 LibreOffice 渲染证据（fonts.conf 雅黑别名 + 渲染 PDF）")
add("ppt_v4", files(
    f"{D}/ppt/proxy_function_gap_full_v4_20261203.pptx",
    f"{D}/ppt/build_full_deck_v4_20261203.py",
    f"{D}/ppt/verify_full_deck_v4_round1_20261203.py",
    f"{D}/ppt/verify_full_deck_v4_round2_20261203.py",
    f"{D}/ppt/verify_full_deck_v4_round3_20261203.py",
    f"{D}/ppt/full_deck_v4_20261203_round1_results.json",
    f"{D}/ppt/full_deck_v4_20261203_round2_results.json",
    f"{D}/ppt/proxy_function_gap_full_v4_20261203_render_verification.json",
    f"{D}/reports/docs/FULL_DECK_V4_20261203.md",
), "导师 PPT v4（14 页，每页 1 大图 66.66%；427+272+131=830 项三轮校验 0 失败含渲染级与确定性重建；当前展示口径）")
add("ppt_v4", sorted(glob(f"{D}/ppt/full_deck_v4_render_20261203", "*")),
    "导师 v4 LibreOffice 渲染证据（fonts.conf + 渲染 PDF + 14 张逐页 PNG）")

# --- paper V2.7 supplemental verification ----------------------------------------------
add("paper_v2_7", files(
    f"{S}/paper_v22_staging/paper_pre_v2_7_snapshot.md",
    f"{S}/paper_v22_staging/v27_legacy.py",
    f"{S}/paper_v22_staging/verify_paper_v27_supplement.py",
), "V2.7 图统一补充核验（pre-V2.7 冻结快照 SHA 90b622bc… + caption 回退助手 + 三轮脚本：128+69+56=253 项 0 失败）")
add("paper_v2_7", sorted(glob(f"{D}/reports/docs", "PAPER_V2_7_SUPPLEMENT_VERIFICATION_20261203_ROUND*.json")),
    "V2.7 补充三轮核验结果 JSON（caption/路径↔v14 manifest、面板结构↔plot_data、caption 数字⊆冻结稿、纯编辑字节守卫、v13 零改动、三路径哈希、PDF 版式）")

# --- NeurIPS package Figure5 copy: picked up by the inherited PKG/figures glob ---

# --- HANDOVER R8 verification -----------------------------------------------------------
add("handover_r8", files(
    f"{S}/handover_staging/verify_handover_r8.py",
), "HANDOVER R8 数字复核脚本（三轮：声明值↔冻结件/独立重算/三路径哈希+披露守卫+索引一致性）")
add("handover_r8", sorted(glob(f"{D}/reports/docs", "HANDOVER_R8_VERIFICATION_20261203_ROUND*.json")),
    "HANDOVER R8 三轮复核结果 JSON（确定性输出，复跑逐字节一致）")

# --- v12.9 release lineage ---------------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_9.json",
    f"{D}/paper/release_index_v12_9_verification.json",
), "v12.9 历史索引/核验（NeurIPS V2.6 重建批次 1021 产物；图统一 v14/PPT v4 未收录触发本次 v12.10）")

# --- v12.10 report + scripts --------------------------------------------------------------
add("figure_unify_v12_10", files(
    f"{D}/reports/docs/FIGURE_UNIFY_V14_RELEASE_V12_10_20261203.md",
    f"{D}/paper/build_release_index_v12_10.py",
    f"{D}/paper/verify_release_index_v12_10.py",
), "图统一 v14 + 论文 V2.7 + NeurIPS V2.7 重建 + PPT v4 收录 + release v12.10 中文报告与构建/核验脚本（本批次）")

REVISIONS = dict(v129.REVISIONS)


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
        "release": "proxy_function_gap_v12_10_figure_unify_v14",
        "release_date": "2026-12-03",
        "supersedes": "deliverables/paper/release_index_v12_9.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.9 全部 1021 项产物重哈希（合法 diverge 修复：论文 V2.7 md/pdf、18 个保留核验 JSON、4 个受控适配核验脚本、NeurIPS 包 V2.7 重建（v14 五图/tex/PDF/README/核验/_work）、checklist/声明 5 件 V2.7 刷新、verify_neurips_checklist.py V2.7 pin、NEURIPS_CHECKLIST_VERIFICATION 三轮 JSON、HANDOVER R8）+ 本轮新增（v14 全套 29 件、slide_group_v4 图 38 件、slide_full_v4 图 49 件、两版 PPT v4 全套+渲染证据+报告、V2.7 补充核验快照/助手/脚本/3 JSON、NeurIPS Figure5 副本、HANDOVER R8 核验脚本+3 JSON、v12.9 lineage 2 件、v12.10 构建/核验脚本+中文报告）；科学数字零改动（论文数字以 V2.7 md 2c8d75ae… 为权威，与 V2.6 90b622bc… 仅图注/指针差异）；v13 图与旧版 deck/PPT 作历史保留、字节未动；staging 重型 npz/原始数据/派生帧不收录",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_10.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()