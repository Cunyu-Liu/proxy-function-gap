#!/usr/bin/env python3
"""Close the ICML 2027 readiness score 94 -> 100 only after hard evidence gates.

Default mode is a read-only dry-run preview; only ``--apply`` edits documents.
Four hard gates must all pass before any score change is even planned:

  1. ``continuation_compact_release_receipt.json`` under the strict3train_p20
     mirror reports ``status=passed`` with ``gate.n_runs == 10`` and the full
     ten-run coverage contract (fold0 LoRA seeds 0-2, fold0 full-probe seeds 0-2,
     folds 1-4 LoRA seed0), and ``continuation_compact_release.zip`` exists with
     SHA256 equal to the receipt's ``archive_sha256``. These strict checks are
     shared with ``e1_submission_finalizer.check_final_release_gate``.
  2. ``continuation_verification.json`` is a passed ``--require-eval`` report
     covering the same ten runs with every train/eval check passed.
  3. ``manuscript/submission_finalizer_receipt.json`` reports ``status=passed``
     and the frozen anonymous bundle actually contains
     ``results/e1_final_release/{receipt,verification}.json`` byte-identical to
     the sanitized mirror files.
  4. The release-gate audit receipt referenced by RELEASE_MANIFEST reports
     ``status=passed`` and was produced against the current anonymous bundle.

When gated in, ``--apply`` updates the current-score declarations and the
closure/Pending statements in README, ICML_2027_READINESS_REPORT.md,
RELEASE_MANIFEST, the project info card and W10 (historical dated notes are
preserved), re-runs the release gate audit against the edited documents, and
writes ``manuscript/readiness_finalizer_receipt.json``. Any missing evidence,
failed gate, edit-plan mismatch or failed post-edit audit leaves every file
byte-identical (document edits and the gate receipt are rolled back); in that
case the receipt is printed to stdout only and nothing is written. No git
commit or push is ever made. Stdlib only, Python 3.9+.
"""
import argparse
import json
import re
import subprocess
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import icml2027_anonymous_bundle as bundle
import e1_continuation_finalizer as contfin
import e1_submission_finalizer as subfin

MANIFEST_REL = subfin.MANIFEST_REL
CONT_DIR_REL = bundle.FINAL_RELEASE_DIR
CONT_RECEIPT_REL = CONT_DIR_REL + "/continuation_compact_release_receipt.json"
CONT_VERIFICATION_REL = CONT_DIR_REL + "/continuation_verification.json"
CONT_ARCHIVE_REL = CONT_DIR_REL + "/" + contfin.ARCHIVE_NAME
SUBMISSION_RECEIPT_REL = subfin.DEFAULT_RECEIPT_REL
ANON_ZIP_REL = bundle.FROZEN_MANUSCRIPT_ZIP
DEFAULT_RECEIPT_REL = "manuscript/readiness_finalizer_receipt.json"
EXPECTED_COVERAGE = contfin.EXPECTED_COVERAGE
DOC_RELS = ["README.md", "ICML_2027_READINESS_REPORT.md", MANIFEST_REL,
            "项目信息卡_2026-12-05.md", "周报/W10_2026-12-05.md"]
# Same declaration pattern the release gate audit uses for score consistency.
DECLARED_SCORE_RE = re.compile(
    r"(?:[Rr]eadiness score|适配评分|综合评分)[：:][\s*]*(\d+)\s*/\s*100")
GATE_RECEIPT_PATH_RE = re.compile(r"Release-gate audit receipt: `([^`]+)`")
CURRENT_SCORE = "94"
TARGET_SCORE = "100"

# Exact current-state fragments; {date} is the apply date. Historical dated
# notes (e.g. the 90 -> 94 progress block) are deliberately left untouched.
EDIT_SPECS = {
    "README.md": [
        ("- Readiness score：**94/100**（从 58 分提升；2026-12-06 SUPV3L1 GSE301408 第三 assay 闭合 +4；"
         "详见 `ICML_2027_READINESS_REPORT.md`）。",
         "- Readiness score：**100/100**（从 58 分提升；2026-12-06 SUPV3L1 GSE301408 第三 assay 闭合 +4；"
         "{date} LoRA 十 run 矩阵与最终预测发布闭合 +6；详见 `ICML_2027_READINESS_REPORT.md`）。"),
        ("- 仍在运行：LoRA fold0/seed1 及后续缩减矩阵（2026-12-06 18:36 更新：243/292）。",
         "- 已闭合（{date}）：LoRA 十 run 缩减矩阵（fold0 LoRA seeds0–2、fold0 full-probe seeds0–2、"
         "folds1–4×seed0）全部通过 --require-eval 验收，最终逐窗预测 compact release 已镜像并入匿名包 "
         "results/e1_final_release/。"),
        ("- 剩余评分缺口：LoRA 五折单种子矩阵（+5）、LoRA 最终预测发布（+1）；第三新蛋白/SPIDR 坐标为可选扩展，"
         "不再是评分门槛。",
         "- 剩余评分缺口：无（LoRA 矩阵 +5 与最终预测发布 +1 已于 {date} 闭合）；第三新蛋白/SPIDR 坐标为可选扩展，"
         "不再是评分门槛。"),
    ],
    "ICML_2027_READINESS_REPORT.md": [
        ("> **评分进展（2026-12-06）：90 → 94/100。**",
         "> **评分进展（{date}）：94 → 100/100。** 上调依据：LoRA 十 run 缩减矩阵（fold0 LoRA seeds0–2、"
         "fold0 full-probe seeds0–2、folds1–4×seed0）全部通过 --require-eval 验收，"
         "continuation_verification.json status=passed 且十 run coverage 完整；compact release 经内部 "
         "SHA256 核验后镜像本地，receipt/verification 已随 submission finalizer 进入匿名包 "
         "results/e1_final_release/；release gate audit passed。+5（矩阵）与 +1（最终预测发布）闭合，"
         "证据见 `manuscript/readiness_finalizer_receipt.json`。\n\n"
         "> **评分进展（2026-12-06）：90 → 94/100。**"),
        ("**ICML 2027 适配评分：94/100。**", "**ICML 2027 适配评分：100/100。**"),
        ("**若只能做一件事：** 完成 LoRA 五折单种子缩减矩阵（+5）并发布 LoRA 最终逐窗预测（+1）。"
         "+4 已由 SUPV3L1 GSE301408 第三坐标级 assay（同等独立 assay 分支）闭合；"
         "联系作者获取第三新蛋白/SPIDR 坐标仍是可选扩展，不再是评分门槛。",
         "**若只能做一件事：** 冻结投稿合规材料（8 页正文、AI 披露、互惠评审与作者 profile）。"
         "+6 已由 LoRA 十 run 矩阵（+5）与最终逐窗预测发布（+1）于 {date} 闭合；"
         "+4 已由 SUPV3L1 GSE301408 第三坐标级 assay（同等独立 assay 分支）闭合；"
         "联系作者获取第三新蛋白/SPIDR 坐标仍是可选扩展，不再是评分门槛。"),
        ("README、审计报告、发布清单、项目信息卡、W10 均为 94/100；W9 的 58/100 为历史记录",
         "README、审计报告、发布清单、项目信息卡、W10 均为 100/100；W9 的 58/100 为历史记录"),
        ("**综合评分：94/100。**", "**综合评分：100/100。**"),
        ("剩余封顶项为 LoRA 五折单种子矩阵（+5）与 LoRA 最终逐窗预测发布（+1）。",
         "LoRA 五折单种子矩阵（+5）与 LoRA 最终逐窗预测发布（+1）已于 {date} 闭合"
         "（十 run 验收、compact release 镜像、匿名包收录）。"),
        ("| LoRA 五折单种子缩减矩阵 | +5 | fold0 三 seed + folds1–4×seed0 全部验收；容量 claim 与结果匹配 |",
         "| LoRA 五折单种子缩减矩阵 | 已闭合 +5 | fold0 三 seed + folds1–4×seed0 全部验收"
         "（{date}，十 run coverage 完整、--require-eval passed）；容量 claim 与结果匹配 |"),
        ("| LoRA 最终逐窗预测发布 | +1 | 缩减矩阵验收后 compact release 打包全部 verified runs 并通过内部 "
         "SHA256；日志、环境、权重校验和紧凑 SPIDR 预测已完成 |",
         "| LoRA 最终逐窗预测发布 | 已闭合 +1 | compact release 已打包全部 verified runs 并通过内部 SHA256"
         "（{date} 镜像本地，receipt/verification 入匿名包 results/e1_final_release/）；"
         "日志、环境、权重校验和紧凑 SPIDR 预测已完成 |"),
    ],
    MANIFEST_REL: [
        ("- Readiness score：94/100", "- Readiness score：100/100"),
        ("| LoRA matrix | fold0 seeds 0–2 and folds1–4×seed0 all pass",
         "| LoRA matrix (closed {date}) | fold0 seeds 0–2 and folds1–4×seed0 all pass"),
        ("| Final predictions | Compact release contains all verified runs",
         "| Final predictions (closed {date}) | Compact release contains all verified runs"),
        ("- LoRA fold0/seed1, seed2, full capacity probe and folds1–4×seed0.\n"
         "- Third novel protein / SPIDR peak coordinates (optional extension): public-source search "
         "exhausted (2026-12-06 deep check); the +4 equivalent-independent-assay branch is closed by the "
         "SUPV3L1 GSE301408 neuronal assay (claim limited to the neg1c source track; not a third novel "
         "protein). Contact authors for coordinates or accept the n=2 boundary for the central "
         "ordering-reversal claim.\n"
         "- Public release of derived predictions and final anonymous artifact; "
         "`e1_continuation_finalizer.py` is waiting for the ten-run contract and will mirror the verified "
         "compact release automatically.\n"
         "- Final OpenReview reciprocal-reviewer and author-profile checks.",
         "- Third novel protein / SPIDR peak coordinates (optional extension): public-source search "
         "exhausted (2026-12-06 deep check); the +4 equivalent-independent-assay branch is closed by the "
         "SUPV3L1 GSE301408 neuronal assay (claim limited to the neg1c source track; not a third novel "
         "protein). Contact authors for coordinates or accept the n=2 boundary for the central "
         "ordering-reversal claim.\n"
         "- Final OpenReview reciprocal-reviewer and author-profile checks.\n\n"
         "Closed on {date} (readiness 94 → 100, `code_rareseq/e1_readiness_finalizer.py`): the LoRA "
         "ten-run contract (fold0 LoRA seeds 0–2, fold0 full-probe seeds 0–2, folds1–4×seed0) passed "
         "--require-eval verification; the verified compact release was mirrored to "
         "`E1_强基线/results/e1_rnafm_finetune_strict3train_p20/` and its receipt/verification are "
         "included in the anonymous bundle at `results/e1_final_release/`. Evidence: "
         "`manuscript/submission_finalizer_receipt.json`, `manuscript/readiness_finalizer_receipt.json`."),
    ],
    "项目信息卡_2026-12-05.md": [
        ("- 当前 readiness score：94/100（从 58 上调；2026-12-06 SUPV3L1 GSE301408 第三坐标级 assay 闭合 +4）；"
         "剩余 LoRA 矩阵（+5）与最终预测发布（+1）；第三新蛋白/SPIDR 坐标为可选扩展。",
         "- 当前 readiness score：100/100（从 58 上调；2026-12-06 SUPV3L1 GSE301408 第三坐标级 assay 闭合 +4；"
         "{date} LoRA 十 run 矩阵与最终预测发布闭合 +6）；第三新蛋白/SPIDR 坐标为可选扩展。"),
        ("- LoRA 容量证据目前仅 fold0/seed0 完整验收；seed1 为 243/292（2026-12-06 18:36 集群复核）。"
         "36 任务尾部 matched control 显示适配效应小幅、蛋白依赖且指标不一致。",
         "- LoRA 十 run 缩减矩阵（fold0 LoRA seeds0–2、fold0 full-probe seeds0–2、folds1–4×seed0）"
         "已于 {date} 全部验收，最终逐窗预测已发布。"
         "36 任务尾部 matched control 显示适配效应小幅、蛋白依赖且指标不一致。"),
        ("1. 完成 LoRA fold0/seed1、seed2 与 folds1–4×seed0 缩减矩阵。",
         "1. LoRA fold0 seeds0–2 与 folds1–4×seed0 缩减矩阵已完成验收（{date}，十 run coverage 完整）。"),
        ("3. 发布 LoRA 最终逐窗预测，更新匿名包与 readiness score。",
         "3. LoRA 最终逐窗预测已发布并入匿名包；readiness score 已更新为 100/100（{date}）。"),
    ],
    "周报/W10_2026-12-05.md": [
        ("**Readiness score：** **94/100**（从 58 分提升；2026-12-06 SUPV3L1 GSE301408 第三 assay 闭合 +4）。",
         "**Readiness score：** **100/100**（从 58 分提升；2026-12-06 SUPV3L1 GSE301408 第三 assay 闭合 +4；"
         "{date} LoRA 十 run 矩阵与最终预测发布闭合 +6）。"),
        ("当前最大剩余评分缺口为 LoRA 五折单种子矩阵（+5）与最终预测发布（+1）。",
         "LoRA 五折单种子矩阵（+5）与最终预测发布（+1）已于 {date} 闭合，readiness 达 100/100。"),
        ("## 4. 剩余 +6 分路径", "## 4. 剩余 +6 分路径（{date} 已全部闭合）"),
        ("| LoRA 五折单种子缩减矩阵 | +5 | seed1 243/292；后续 seed/fold 未完成 |",
         "| LoRA 五折单种子缩减矩阵 | 已闭合 +5 | 十 run（fold0 LoRA seeds0–2、full-probe seeds0–2、"
         "folds1–4×seed0）全部验收，coverage 完整 |"),
        ("| LoRA 最终逐窗预测发布 | +1 | 打包管线已验证，最终矩阵归档待完成 |",
         "| LoRA 最终逐窗预测发布 | 已闭合 +1 | compact release 已镜像并通过内部 SHA256，"
         "receipt/verification 已入匿名包 results/e1_final_release/ |"),
    ],
}


def sha256_file(path):
    return bundle.sha256_file(path)


def declared_scores(text):
    return DECLARED_SCORE_RE.findall(text)


def _load_json(path):
    path = Path(path)
    if not path.is_file():
        return None, "missing"
    try:
        return json.loads(path.read_text(encoding="utf-8")), None
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        return None, f"unreadable: {exc}"


# Strict ten-run contract checks: single shared implementation with the
# submission finalizer (receipt coverage/n_runs, verification require-eval).
check_continuation_receipt = subfin.check_continuation_receipt
check_continuation_verification = subfin.check_continuation_verification
check_continuation_archive = subfin.check_continuation_archive


def check_submission_bundle(repo_root):
    repo_root = Path(repo_root)
    entry = {"path": SUBMISSION_RECEIPT_REL, "exists": False, "status": None,
             "bundle": ANON_ZIP_REL, "reasons": [], "final_release_files": []}
    receipt, error = _load_json(repo_root / SUBMISSION_RECEIPT_REL)
    if error:
        entry["reasons"].append("submission_receipt_" + error)
    else:
        entry["exists"] = True
        entry["status"] = receipt.get("status")
        if entry["status"] != "passed":
            entry["reasons"].append("submission_receipt_not_passed")
    zip_path = repo_root / ANON_ZIP_REL
    if not zip_path.is_file():
        entry["reasons"].append("anonymous_bundle_missing")
        entry["passed"] = False
        return entry
    try:
        with zipfile.ZipFile(zip_path) as archive:
            names = set(archive.namelist())
            for bundle_rel, repo_rel in bundle.FINAL_RELEASE_SOURCES:
                arc = bundle.BUNDLE_ROOT + "/" + bundle_rel
                record = {"bundle": bundle_rel, "source": repo_rel,
                          "in_bundle": arc in names, "content_match": False}
                if arc not in names:
                    entry["reasons"].append("bundle_missing:" + bundle_rel)
                else:
                    source_path = repo_root / repo_rel
                    if not source_path.is_file():
                        entry["reasons"].append("mirror_missing:" + repo_rel)
                    else:
                        expected, _ = bundle.sanitize_bytes(source_path.read_bytes())
                        record["content_match"] = archive.read(arc) == expected
                        if not record["content_match"]:
                            entry["reasons"].append("bundle_content_mismatch:" + bundle_rel)
                entry["final_release_files"].append(record)
    except zipfile.BadZipFile:
        entry["reasons"].append("anonymous_bundle_unreadable")
    entry["passed"] = not entry["reasons"]
    return entry


def check_release_gate_audit(repo_root):
    repo_root = Path(repo_root)
    entry = {"receipt": None, "status": None, "reasons": []}
    manifest_path = repo_root / MANIFEST_REL
    if not manifest_path.is_file():
        entry["reasons"].append("manifest_missing")
        entry["passed"] = False
        return entry
    match = GATE_RECEIPT_PATH_RE.search(manifest_path.read_text(encoding="utf-8"))
    if not match:
        entry["reasons"].append("gate_receipt_sentence_missing")
        entry["passed"] = False
        return entry
    entry["receipt"] = match.group(1)
    receipt, error = _load_json(repo_root / entry["receipt"])
    if error:
        entry["reasons"].append("gate_receipt_" + error)
        entry["passed"] = False
        return entry
    entry["status"] = receipt.get("status")
    if entry["status"] != "passed":
        entry["reasons"].append("gate_receipt_not_passed")
    checks = receipt.get("checks") or {}
    entry["failed_checks"] = [k for k, c in checks.items() if not c.get("passed")]
    if entry["failed_checks"]:
        entry["reasons"].append("gate_receipt_failed_checks")
    zip_path = repo_root / ANON_ZIP_REL
    if not zip_path.is_file():
        entry["reasons"].append("anonymous_bundle_missing")
    elif receipt.get("anonymous_bundle_sha256") != sha256_file(zip_path):
        entry["reasons"].append("gate_receipt_stale_bundle_sha")
    entry["passed"] = not entry["reasons"]
    return entry


def evaluate_gates(repo_root):
    gates = {
        "continuation_receipt": check_continuation_receipt(repo_root),
        "continuation_verification": check_continuation_verification(repo_root),
        "continuation_archive": check_continuation_archive(repo_root),
        "submission_bundle": check_submission_bundle(repo_root),
        "release_gate_audit": check_release_gate_audit(repo_root),
    }
    gates["passed"] = all(g["passed"] for g in gates.values())
    return gates


def plan_edits(repo_root, date_str):
    plans, errors = {}, []
    for rel in DOC_RELS:
        path = Path(repo_root) / rel
        if not path.is_file():
            errors.append(f"{rel}: document missing")
            continue
        text = path.read_text(encoding="utf-8")
        before = sorted(set(declared_scores(text)))
        if before != [CURRENT_SCORE]:
            errors.append(f"{rel}: current declared scores {before} != ['{CURRENT_SCORE}']")
        new_text = text
        applied = 0
        for old_template, new_template in EDIT_SPECS[rel]:
            old = old_template.format(date=date_str)
            new = new_template.format(date=date_str)
            count = new_text.count(old)
            if count != 1:
                errors.append(f"{rel}: expected 1 occurrence, found {count}: {old[:60]}...")
                continue
            new_text = new_text.replace(old, new)
            applied += 1
        after = sorted(set(declared_scores(new_text)))
        if after != [TARGET_SCORE]:
            errors.append(f"{rel}: planned declared scores {after} != ['{TARGET_SCORE}']")
        plans[rel] = {"original": text, "new_text": new_text, "n_replacements": applied,
                      "scores_before": before, "scores_after_planned": after}
    return plans, errors


def run_gate_audit(repo_root, out_path):
    return subfin.run_gate_audit(repo_root, out_path)


def _write_receipt(out_path, receipt):
    out_path = Path(out_path)
    contfin.write_atomic(out_path, (json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
                         .encode("utf-8"))
    return receipt


def finalize(repo_root, out_path=None, apply=False, date_str=None):
    repo_root = Path(repo_root).resolve()
    out_path = Path(out_path).resolve() if out_path else repo_root / DEFAULT_RECEIPT_REL
    date_str = date_str or datetime.now().strftime("%Y-%m-%d")
    head = subprocess.run(["git", "-C", str(repo_root), "rev-parse", "HEAD"],
                          capture_output=True, text=True)
    receipt = {
        "status": "blocked",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "date_stamp": date_str,
        "mode": "apply" if apply else "dry_run",
        "repo_root": str(repo_root),
        "repo_head": head.stdout.strip() if head.returncode == 0 else None,
        "finalizer_script_sha256": sha256_file(Path(__file__).resolve()),
        "readiness_before": None,
        "readiness_after": None,
        "readiness_score_modified": False,
        "git_commit": False,
        "rolled_back": False,
        "gates": evaluate_gates(repo_root),
    }
    if not receipt["gates"]["passed"]:
        return receipt

    plans, errors = plan_edits(repo_root, date_str)
    receipt["readiness_before"] = {rel: p["scores_before"] for rel, p in plans.items()}
    receipt["edit_plan"] = {
        rel: {"n_replacements": p["n_replacements"],
              "sha256_before": bundle.sha256_bytes(p["original"].encode("utf-8")),
              "sha256_after_planned": bundle.sha256_bytes(p["new_text"].encode("utf-8"))}
        for rel, p in plans.items()}
    if errors:
        receipt["status"] = "failed"
        receipt["plan_errors"] = errors
        return receipt
    if not apply:
        receipt["status"] = "dry_run_passed"
        return receipt

    gate_rel = f"manuscript/release_gate_audit_{date_str}.json"
    gate_out = repo_root / gate_rel
    gate_preexisted = gate_out.is_file()
    gate_original = gate_out.read_bytes() if gate_preexisted else None
    written = []
    try:
        for rel in DOC_RELS:
            contfin.write_atomic(repo_root / rel, plans[rel]["new_text"].encode("utf-8"))
            written.append(rel)
        gate_result = run_gate_audit(repo_root, gate_out)
        receipt["gate_audit"] = gate_result
        if not gate_result["passed"]:
            raise RuntimeError("post-edit release gate audit failed: "
                               + ",".join(gate_result.get("failed_checks", [])))
        gate_sha = sha256_file(gate_out)
        manifest_path = repo_root / MANIFEST_REL
        updated = subfin.update_gate_receipt_sentence(
            manifest_path.read_text(encoding="utf-8"), gate_rel, gate_sha)
        contfin.write_atomic(manifest_path, updated.encode("utf-8"))
        receipt["gate_receipt"] = {"path": gate_rel, "sha256": gate_sha}
        after = {}
        for rel in DOC_RELS:
            after[rel] = sorted(set(declared_scores(
                (repo_root / rel).read_text(encoding="utf-8"))))
        receipt["readiness_after"] = after
        if any(scores != [TARGET_SCORE] for scores in after.values()):
            raise RuntimeError(f"post-edit declared scores inconsistent: {after}")
        receipt["readiness_score_modified"] = True
        receipt["edits"] = {
            rel: {"n_replacements": plans[rel]["n_replacements"],
                  "sha256_before": bundle.sha256_bytes(plans[rel]["original"].encode("utf-8")),
                  "sha256_after": sha256_file(repo_root / rel)}
            for rel in DOC_RELS}
        receipt["status"] = "passed"
        return _write_receipt(out_path, receipt)
    except Exception as exc:
        for rel in written:
            contfin.write_atomic(repo_root / rel, plans[rel]["original"].encode("utf-8"))
        if gate_preexisted:
            contfin.write_atomic(gate_out, gate_original)
        elif gate_out.exists():
            gate_out.unlink()
        receipt["rolled_back"] = True
        receipt["status"] = "failed"
        receipt["error"] = f"{type(exc).__name__}: {exc}"
        return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--out", type=Path, default=None,
                        help=f"finalizer receipt, written only on a successful --apply "
                             f"(default: <repo-root>/{DEFAULT_RECEIPT_REL})")
    parser.add_argument("--apply", action="store_true",
                        help="edit the five documents and run the release audit; "
                             "default is a read-only dry-run preview")
    args = parser.parse_args()
    repo_root = args.repo_root.resolve()
    receipt = finalize(repo_root, args.out, args.apply)
    summary = {
        "status": receipt["status"],
        "mode": receipt["mode"],
        "gates_passed": receipt["gates"]["passed"],
        "gates": {name: {"passed": gate["passed"], "reasons": gate["reasons"]}
                  for name, gate in receipt["gates"].items() if name != "passed"},
        "edit_plan": {rel: plan["n_replacements"]
                      for rel, plan in receipt.get("edit_plan", {}).items()},
        "plan_errors": receipt.get("plan_errors", []),
        "gate_audit_status": receipt.get("gate_audit", {}).get("status"),
        "rolled_back": receipt["rolled_back"],
        "readiness_score_modified": receipt["readiness_score_modified"],
        "git_commit": receipt["git_commit"],
        "receipt_written": str(args.out.resolve()) if (args.out and receipt["status"] == "passed")
        else (str(repo_root / DEFAULT_RECEIPT_REL) if receipt["status"] == "passed" else None),
    }
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    if receipt["status"] in ("passed", "dry_run_passed"):
        return 0
    if receipt["status"] == "blocked":
        return 2
    return 1


if __name__ == "__main__":
    raise SystemExit(main())