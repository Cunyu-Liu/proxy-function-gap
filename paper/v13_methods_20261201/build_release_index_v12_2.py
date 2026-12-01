#!/usr/bin/env python3
"""Build deliverables/paper/release_index_v12_2.json (2026-12-01 final).

Supersedes release_index_v12_1.json (v12 / v12.1 kept as history). Changes:
- re-hash all current diverge (17 items: paper V2.2 final md/pdf + verification
  + MBO supplement verification + render script, CTC appendix §12b and re-issued
  §11b verification, HANDOVER / eight-dimension R2 + verification + verify
  script);
- add CTC v2.1 report+staging, learned-gate ablation report+staging,
  exchangeability note+report+staging, appendix §12b verification, full-deck
  PPT v2.2 set, reproducibility A+ package (reproducibility/ 7 items + MANIFEST
  + verification, scripts/data_download/ 8 py + README + dry_run results,
  DATA_AVAILABILITY.md), PAPER_V2_3_FINAL / FULL_DECK_V2_2 / HANDOVER_FINAL_R2 /
  APPENDIX_12B_INTEGRATION / CTC_GATE_V2_1 / LEARNED_GATE_ABLATION /
  EXCHANGEABILITY_NOTE_REPORT / REPRODUCIBILITY_APLUS reports, paper V2.3
  supplement verification JSONs, and v12.1 release lineage.
Hashes computed with hashlib; independent shasum/openssl re-verification in
verify_release_index_v12_2.py.
"""
import json
import os
from datetime import datetime, timezone

import build_release_index_v12_1 as v121

ROOT = v121.ROOT
D = "deliverables"
S = ".pool_staging"
files, glob, sha256 = v121.files, v121.glob, v121.sha256

MANIFEST = list(v121.MANIFEST)


def add(category, rels, source):
    for r in rels:
        MANIFEST.append((category, r, source))


SOURCE_OVERRIDES = dict(v121.SOURCE_OVERRIDES)
SOURCE_OVERRIDES.update({
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.md":
        "论文 V2.2 定稿（2026-12-01 最终版，含 §12b 交换性注记与全部修正；当前投稿口径）",
    f"{D}/paper/PAPER1_RGS_METHODS_V2_2_20261201.pdf":
        "论文 V2.2 定稿 PDF（2026-12-01 最终渲染）",
    f"{D}/paper/CTC_THEOREM_APPENDIX_20261130.md":
        "CTC 定理附录（2026-12-01 增补 §11b MBO 不可比性 + §12b 交换性注记；核验见 CTC_APPENDIX_11B/12B_VERIFICATION）",
})

# --- paper V2.3 final report + supplement verification -------------------------
add("paper_v2_3_final", files(
    f"{D}/reports/docs/PAPER_V2_3_FINAL_20261201.md",
    f"{S}/paper_v22_staging/verify_paper_v23_supplement.py",
), "论文 V2.3 定稿报告（V2.2 定稿 md/pdf 的补充核验轮）与核验脚本")
add("paper_v2_3_final", glob(f"{D}/reports/docs", "PAPER_V2_3_SUPPLEMENT_VERIFICATION_20261201_ROUND*.json"),
    "论文 V2.3 补充三轮核验结果")

# --- CTC appendix §12b -----------------------------------------------------------
add("ctc_appendix_12b", files(
    f"{D}/reports/docs/CTC_APPENDIX_12B_VERIFICATION_20261201.json",
    f"{D}/reports/docs/APPENDIX_12B_INTEGRATION_20261201.md",
    f"{S}/ctc_theorem_appendix/verify_ctc_appendix_12b.py",
    f"{S}/ctc_theorem_appendix/appendix_12b_integration_protocol.json",
    f"{S}/ctc_theorem_appendix/appendix_12b_integration_protocol_sha256.txt",
    f"{S}/ctc_theorem_appendix/appendix_pre_12b_snapshot.md",
), "附录 §12b（交换性注记）整合报告/核验/冻结协议/整合前快照")

# --- CTC-Gate v2.1 ----------------------------------------------------------------
add("ctc_gate_v2_1", files(
    f"{D}/reports/docs/CTC_GATE_V2_1_20261201.md",
), "CTC-Gate v2.1 实验报告（本地）")
add("staging_ctc_gate_v2_1",
    glob(f"{S}/ctc_gate_v2_1_staging/results", "*.json")
    + glob(f"{S}/ctc_gate_v2_1_staging/results", "*.log")
    + files(f"{S}/ctc_gate_v2_1_staging/ctc_gate_v2_1_frozen_protocol.json",
            f"{S}/ctc_gate_v2_1_staging/input_manifest.json",
            f"{S}/ctc_gate_v2_1_staging/input_manifest_after.json",
            f"{S}/ctc_gate_v2_1_staging/report_fidelity_audit.json"),
    "远端 paper1_ctc_gate_v2_1/ 冻结协议/summary/复核/报告保真审计本地 staging 副本")

# --- learned gate ablation ----------------------------------------------------------
add("learned_gate", files(
    f"{D}/reports/docs/LEARNED_GATE_ABLATION_20261201.md",
), "学习门控消融实验报告（本地）")
add("staging_learned_gate",
    glob(f"{S}/learned_gate_staging/results", "*.json")
    + glob(f"{S}/learned_gate_staging/protocol", "*.json")
    + files(f"{S}/learned_gate_staging/cluster_structure.json"),
    "远端 paper1_learned_gate_v1/ 冻结协议/summary/逐折/复核/簇结构本地 staging 副本")

# --- exchangeability note -------------------------------------------------------------
add("exchangeability", files(
    f"{D}/paper/EXCHANGEABILITY_NOTE_20261201.md",
    f"{D}/reports/docs/EXCHANGEABILITY_NOTE_REPORT_20261201.md",
), "交换性注记正文（附录 §12b 源）与实验报告（本地）")
add("staging_exchangeability",
    glob(f"{S}/exchangeability_staging/results", "*.json")
    + glob(f"{S}/exchangeability_staging/protocol", "*.json"),
    "远端 paper1_exchangeability_note_v1/ 冻结协议/审计/MC/normrank 附录/复核本地 staging 副本")

# --- PPT full deck v2.2 ----------------------------------------------------------------
add("ppt_v2_2", files(
    f"{D}/ppt/proxy_function_gap_rgs_full_v2_2_20261201.pptx",
    f"{D}/ppt/build_rgs_full_deck_v2_2_20261201.py",
    f"{D}/ppt/verify_rgs_full_deck_v2_2_20261201.py",
    f"{D}/ppt/proxy_function_gap_rgs_full_v2_2_20261201_verification.json",
    f"{D}/reports/docs/FULL_DECK_V2_2_20261201.md",
), "导师版 PPT v2.2（定稿口径）pptx/构建/校验/三轮核验/报告")
add("ppt_v2_2",
    [f"{D}/ppt/full_deck_v2_2_render_20261201/proxy_function_gap_rgs_full_v2_2_20261201.pdf"]
    + [f"{D}/ppt/full_deck_v2_2_render_20261201/slide_{i:02d}.png" for i in range(1, 24)]
    + [f"{D}/ppt/full_deck_v2_2_render_20261201/fontconfig/fonts.conf"],
    "导师版 v2.2 LibreOffice 渲染证据（PDF+23 页 PNG+字体配置）")

# --- handover final R2 -------------------------------------------------------------------
add("handover_final_r2", files(
    f"{D}/reports/docs/HANDOVER_FINAL_R2_20261201.md",
    f"{S}/handover_staging/git_state_r2.json",
    f"{S}/handover_staging/remote_results_dirs_r2.txt",
), "最终交接 R2（本地撰写；远端目录/git 状态只读快照）")

# --- reproducibility A+ package ------------------------------------------------------------
RP = f"{D}/reports/docs/reproducibility"
add("reproducibility_aplus", files(
    f"{D}/reports/docs/REPRODUCIBILITY_APLUS_20261201.md",
    "DATA_AVAILABILITY.md",
    f"{RP}/MANIFEST_SHA256_20261201.json",
    f"{RP}/conda_env_lucaone_cu128.yml",
    f"{RP}/gpu_info.csv",
    f"{RP}/nvidia_smi.txt",
    f"{RP}/os_release.txt",
    f"{RP}/requirements_freeze.txt",
    f"{RP}/torch_cuda_info.txt",
    f"{RP}/uname.txt",
), "可复现 A+ 包：报告、数据可用性声明、环境 7 件与 SHA-256 清单")
add("reproducibility_aplus",
    glob(f"{RP}/verification", "round*_results.json")
    + glob(f"{RP}/verification/audit_local_round3", "*.json")
    + glob(f"{RP}/verification/dry_run_round2", "*.json"),
    "可复现包三轮核验 + 本地审计 + dry_run 复核结果")
add("reproducibility_aplus",
    glob("scripts/data_download", "*.py")
    + files("scripts/data_download/README.md")
    + glob("scripts/data_download/results/dry_run_20261201", "*.json"),
    "数据下载脚本 8 件 + README + dry_run 结果（本地）")
add("staging_repro_aplus",
    glob(f"{S}/repro_aplus_staging/pretest", "*.json")
    + files(f"{S}/repro_aplus_staging/remote_raw_hashes_20261201.json",
            f"{S}/repro_aplus_staging/verify_repro_aplus.py")
    + glob(f"{S}/repro_aplus_staging/remote_export", "*.yml")
    + glob(f"{S}/repro_aplus_staging/remote_export", "*.csv")
    + glob(f"{S}/repro_aplus_staging/remote_export", "*.txt")
    + glob(f"{S}/repro_aplus_staging/remote_export/protocols", "*.json")
    + glob(f"{S}/repro_aplus_staging/remote_export/scripts", "*.py"),
    "远端环境/协议/脚本导出与原始数据哈希清单的本地 staging 副本（可复现包证据链）")

# --- v12.1 release lineage ------------------------------------------------------------------
add("release_lineage", files(
    f"{D}/paper/release_index_v12_1.json",
    f"{D}/paper/release_index_v12_1_verification.json",
    f"{D}/paper/build_release_index_v12_1.py",
    f"{D}/paper/verify_release_index_v12_1.py",
    f"{D}/reports/docs/RELEASE_V12_1_20261201.md",
), "v12.1 历史索引/核验/脚本/报告（v12.1 核验重跑显示 17 项 diverge，触发本次 v12.2 终版刷新）")

REVISIONS = dict(v121.REVISIONS)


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
        "release": "proxy_function_gap_v12_2_final",
        "release_date": "2026-12-01",
        "supersedes": "deliverables/paper/release_index_v12_1.json",
        "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "status": "DRAFT_NOT_SUBMITTED",
        "scope_note": "v12.1 全部产物（17 项 diverge 已按当前内容重哈希）+ 本轮新增（V2.2 定稿/V2.3 补充核验、附录 §12b、CTC v2.1、学习门控、交换性注记、导师 PPT v2.2、可复现 A+ 包、HANDOVER_FINAL_R2）；旧版论文/deck 作历史保留于 lineage；staging 重型 npz/原始数据/派生帧不收录（summary 级为准）",
        "hash_algorithm": "SHA-256",
        "n_artifacts": len(artifacts),
        "total_bytes": sum(e["bytes"] for e in artifacts),
        "artifacts": artifacts,
    }
    out = os.path.join(ROOT, f"{D}/paper/release_index_v12_2.json")
    with open(out, "w", encoding="utf-8") as f:
        json.dump(index, f, ensure_ascii=False, indent=1)
        f.write("\n")
    print(f"wrote {out}: {len(artifacts)} artifacts, {index['total_bytes']} bytes")


if __name__ == "__main__":
    main()