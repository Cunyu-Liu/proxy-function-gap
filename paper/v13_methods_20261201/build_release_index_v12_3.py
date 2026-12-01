#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_3.json (2026-12-01 final).

Supersedes release_index_v12_2.json (v12/v12.1/v12.2 kept as history). Changes:
- re-hash all current diverge (24 items: paper V2.4 revision written in place
  into V2_2-named md/pdf + renderer + verification JSONs, v13.2 Figure1/3
  in-place updates, HANDOVER / eight-dimension R3 + verification + verify
  script);
- add RGS_V3_2_ABSTAIN report+evidence+audit+staging, HEK_N50_V4
  report+evidence+staging, RBM20_SPLICE_V2 / RBM20_SPLICE_35M / GSE349290_V2
  reports+staging, PAPER_V2_4 / FIGURES_V13_2 / FULL_DECK_V2_3 /
  GROUP_MEETING_V2_2 / HANDOVER_FINAL_R3 reports, paper V2.4 supplement
  verification, v13.2 build/verify scripts + manifest + plot_data + new frozen
  source copies, full-deck PPT v2.3 set, group-meeting PPT v2.2 set, and v12.2
  release lineage.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_3.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_2 as v122

ROOT = v122.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v122.files, v122.glob, v122.sha256

MANIFEST = list(v122.MANIFEST)


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v122.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.md":
        "论文 V2.4 定稿（修订批次 V2.4 原地更新，文件名保持 V2_2；RGS v3.2 弃权门控 headline 整合；当前投稿口径）",
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf":
        "论文 V2.4 定稿 PDF（修订批次 V2.4 重渲染，文件名保持 V2_2）",
    f"{S}/paper_v22_staging/render_v22_pdf.py":
        "论文 V2.4 定稿渲染器（原地更新）",
    **{f"{D}/figures/v13/Figure{i}_{n}.{ext}":
       "本地确定性构建（v13.2，build_v13_2_figures.py 原地更新 Figure1/3；Figure2/4 与 v13.1 逐字节一致，基线核验见 v13_2_baseline_figure24.json）"
       for i, n in [(1, "rgs_v3_multisurface"), (3, "external")]
       for ext in ("pdf", "png", "svg")},
})

# --- paper V2.4 revision batch -------------------------------------------------
add("paper_v2_4", files(
    f"{D}/reports/docs/PAPER_V2_4_20261201.md",
    f"{S}/paper_v22_staging/verify_paper_v24_supplement.py",
), "论文 V2.4 修订批次报告（弃权门控 headline 整合）与补充核验脚本")
add("paper_v2_4", glob(f"{D}/reports/docs", "PAPER_V2_4_SUPPLEMENT_VERIFICATION_20261201_ROUND*.json"),
    "论文 V2.4 补充三轮核验结果（902 项 0 失败）")

# --- figures v13.2 ---------------------------------------------------------------
add("figures_v13_2", files(
    f"{D}/figures/v13/build_v13_2_figures.py",
    f"{D}/figures/v13/verify_v13_2_round1.py",
    f"{D}/figures/v13/verify_v13_2_round2.py",
    f"{D}/figures/v13/verify_v13_2_round3.py",
    f"{D}/figures/v13/source_manifest_v13_2.json",
    f"{D}/figures/v13/v13_2_plot_data.json",
    f"{D}/reports/docs/FIGURES_V13_2_20261201.md",
), "v13.2 构建/校验脚本、数据清单与交付报告（Figure1/3 原地更新，见 figures_v13 类）")
add("figures_v13_2",
    glob(f"{D}/figures/v13/verification", "v13_2_round*_results.json")
    + files(f"{D}/figures/v13/verification/v13_2_baseline_figure24.json"),
    "v13.2 三轮核验结果 + Figure2/4 基线逐字节一致核验")

# --- PPT full deck v2.3 ------------------------------------------------------------
add("ppt_v2_3", files(
    f"{D}/ppt/proxy_function_gap_rgs_full_v2_3_20261201.pptx",
    f"{D}/ppt/build_rgs_full_deck_v2_3_20261201.py",
    f"{D}/ppt/verify_rgs_full_deck_v2_3_20261201.py",
    f"{D}/ppt/proxy_function_gap_rgs_full_v2_3_20261201_verification.json",
    f"{D}/reports/docs/FULL_DECK_V2_3_20261201.md",
), "导师版 PPT v2.3（V2.4 定稿口径）pptx/构建/校验/三轮核验/报告")
add("ppt_v2_3",
    [f"{D}/ppt/full_deck_v2_3_render_20261201/proxy_function_gap_rgs_full_v2_3_20261201.pdf"]
    + [f"{D}/ppt/full_deck_v2_3_render_20261201/slide_{i:02d}.png" for i in range(1, 26)]
    + [f"{D}/ppt/full_deck_v2_3_render_20261201/fontconfig/fonts.conf"],
    "导师版 v2.3 LibreOffice 渲染证据（PDF+25 页 PNG+字体配置）")

# --- PPT group meeting v2.2 ----------------------------------------------------------
add("ppt_gm_v2_2", files(
    f"{D}/ppt/proxy_function_gap_group_meeting_v2_2_20261201.pptx",
    f"{D}/ppt/build_group_meeting_deck_v2_2_20261201.py",
    f"{D}/ppt/verify_group_meeting_deck_v2_2_20261201.py",
    f"{D}/ppt/verify_group_meeting_deck_v2_2_render_20261201.py",
    f"{D}/ppt/proxy_function_gap_group_meeting_v2_2_20261201_verification.json",
    f"{D}/ppt/proxy_function_gap_group_meeting_v2_2_20261201_render_verification.json",
    f"{D}/reports/docs/GROUP_MEETING_DECK_V2_2_20261201.md",
), "组会版 PPT v2.2（V2.4 定稿口径）pptx/构建/校验/静态+渲染核验/报告")
add("ppt_gm_v2_2", files(
    f"{D}/ppt/group_meeting_v2_2_render_20261201/proxy_function_gap_group_meeting_v2_2_20261201.pdf",
), "组会版 v2.2 渲染 PDF（2026-12-01 自 /tmp/gm_v22_render/ 固化，SHA-256 同源一致）")

# --- RGS v3.2 abstain ------------------------------------------------------------------
add("rgs_v3_2_abstain", files(
    f"{D}/reports/docs/RGS_V3_2_ABSTAIN_20261201.md",
    f"{D}/reports/docs/RGS_V3_2_ABSTAIN_REPORT_AUDIT_20261201.json",
), "RGS v3.2 预注册弃权门控实验报告 + 报告审计 JSON（本地）")
add("rgs_v3_2_abstain",
    glob(f"{D}/reports/docs/RGS_V3_2_ABSTAIN_20261201_evidence", "*.json")
    + glob(f"{D}/reports/docs/RGS_V3_2_ABSTAIN_20261201_evidence", "*sha256.txt"),
    "RGS v3.2 冻结协议/gate 审计/dev_stats/summary/复核本地证据副本")
add("staging_rgs_v3_2_abstain",
    glob(f"{S}/rgs_v3_2_abstain_staging/results", "*.json")
    + files(f"{S}/rgs_v3_2_abstain_staging/rgs_v3_2_abstain_frozen_protocol.json",
            f"{S}/rgs_v3_2_abstain_staging/protocol_sha256.txt",
            f"{S}/rgs_v3_2_abstain_staging/input_hashes.json",
            f"{S}/rgs_v3_2_abstain_staging/r3_inputs/paper1_hek_n50_v4/results/summary.json",
            f"{S}/rgs_v3_2_abstain_staging/r3_inputs/paper1_hek_n50_v4/results/gate_audit.json"),
    "远端 paper1_rgs_v3_2_abstain/ 冻结协议/summary/gate 审计/复核/输入哈希本地 staging 副本（r3_inputs 重型 npz/tsv.gz 不收录）")

# --- HEK N50 v4 ---------------------------------------------------------------------------
add("hek_n50_v4", files(
    f"{D}/reports/docs/HEK_N50_V4_20261201.md",
), "HEK N50 v4 实验报告（本地）")
add("hek_n50_v4",
    glob(f"{D}/reports/docs/HEK_N50_V4_20261201_evidence", "*.json")
    + glob(f"{D}/reports/docs/HEK_N50_V4_20261201_evidence", "*sha256.txt"),
    "HEK N50 v4 冻结协议/gate 审计/簇重采样普查/tie 守卫/复核本地证据副本")
add("staging_hek_n50_v4", files(
    f"{S}/hek_n50_v4_staging/hek_n50_v4_frozen_protocol.json",
), "远端 paper1_hek_n50_v4/ 冻结协议本地 staging 副本")

# --- RBM20 splice v2 / 35M ------------------------------------------------------------------
add("rbm20_splice_v2", files(
    f"{D}/reports/docs/RBM20_SPLICE_V2_20261201.md",
), "RBM20 splice v2 实验报告（本地）")
add("staging_rbm20_splice_v2",
    glob(f"{S}/rbm20_splice_v2_staging/round3_data", "*.json")
    + files(f"{S}/rbm20_splice_v2_staging/rbm20_splice_v2_frozen_protocol.json"),
    "远端 paper1_rbm20_splice_v2/ 冻结协议/summary/headline/复核本地 staging 副本（嵌入/分数 npz 与派生帧不收录）")
add("rbm20_splice_35m", files(
    f"{D}/reports/docs/RBM20_SPLICE_35M_20261201.md",
), "RBM20 splice 35M 实验报告（本地）")
add("staging_rbm20_splice_35m",
    glob(f"{S}/rbm20_splice_35m_staging/round3_data", "*.json")
    + files(f"{S}/rbm20_splice_35m_staging/rbm20_splice_35m_frozen_protocol.json",
            f"{S}/rbm20_splice_35m_staging/anchors_extracted.json",
            f"{S}/rbm20_splice_35m_staging/round2_results.json"),
    "远端 paper1_rbm20_splice_35m/ 冻结协议/summary/锚点/复核本地 staging 副本（嵌入/分数 npz 与派生帧不收录）")

# --- GSE349290 v2 ----------------------------------------------------------------------------
add("gse349290_v2", files(
    f"{D}/reports/docs/GSE349290_V2_20261201.md",
), "GSE349290 v2 实验报告（本地）")
add("staging_gse349290_v2",
    glob(f"{S}/gse349290_v2_staging/results", "*.json")
    + files(f"{S}/gse349290_v2_staging/gse349290_v2_frozen_protocol.json",
            f"{S}/gse349290_v2_staging/gse349290_v2_protocol_sha256.txt"),
    "远端 paper1_gse349290_v2/ 冻结协议/summary/审计/复核本地 staging 副本")

# --- handover final R3 -------------------------------------------------------------------------
add("handover_final_r3", files(
    f"{D}/reports/docs/HANDOVER_FINAL_R3_20261201.md",
    f"{S}/handover_staging/git_state_r3.json",
    f"{S}/handover_staging/remote_results_dirs_r3.txt",
), "最终交接 R3（本地撰写；远端目录/git 状态只读快照）")

# --- v12.2 release lineage -----------------------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_2.json",
    f"{D}/paper/release_index_v12_2_verification.json",
    f"{D}/paper/build_release_index_v12_2.py",
    f"{D}/paper/verify_release_index_v12_2.py",
    f"{D}/reports/docs/RELEASE_V12_2_20261201.md",
), "v12.2 历史索引/核验/脚本/报告（v12.2 核验重跑显示 24 项 diverge，触发本次 v12.3 终版刷新）")

REVISIONS = dict(v122.REVISIONS)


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
        "release": "proxy_function_gap_v12_3_final",
        "release_date": "2026-12-01",
        "supersedes": "deliverables/paper/release_index_v12_2.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.2 全部产物（24 项 diverge 已按当前内容重哈希）+ 本轮新增（论文 V2.4 修订批次、图 v13.2、导师 PPT v2.3、组会 PPT v2.2、RGS v3.2 弃权门控、HEK N50 v4、RBM20 splice v2/35M、GSE349290 v2、HANDOVER_FINAL_R3）；旧版论文/deck 作历史保留于 lineage；staging 重型 npz/原始数据/派生帧不收录（summary 级为准）",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_3.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()