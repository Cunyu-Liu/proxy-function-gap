#!/usr/bin/env python3
"""Build the deterministic ICML 2027 anonymous code bundle from the authoritative repo.

Code (``code_rareseq/*.py``) and the selected compact results/figures are synced
from the authoritative repo (``--repo-root``); the bundle-specific README is taken
from the anonymous source tree (``--source``). Identity-bearing tokens (cluster
tenant prefix, local usernames, GitHub identity, cluster host) are replaced with
``<CLUSTER_ROOT>/anonymous``-style placeholders, then every payload is scanned for
names, institution, local paths, emails and cluster hosts. The archive is written
with sorted entries and a fixed timestamp so repeated builds are byte-identical.
A ``results/MANIFEST.sha256`` is generated inside the archive and a build receipt
is written next to the output. The frozen ``manuscript/icml2027_anonymous_code.zip``
is never the default target and existing outputs are refused without ``--force``.
"""
import argparse
import ast
import hashlib
import io
import json
import re
import subprocess
import zipfile
from datetime import datetime, timezone
from pathlib import Path

BUNDLE_ROOT = "icml2027_anonymous"
FIXED_DATE_TIME = (2026, 12, 6, 0, 0, 0)
DEFAULT_SOURCE_REL = "../artifacts/icml2027_anonymous"
DEFAULT_OUTPUT_REL = "artifacts/icml2027_anonymous_code.zip"
FROZEN_MANUSCRIPT_ZIP = "manuscript/icml2027_anonymous_code.zip"

TEXT_SUFFIXES = {".py", ".md", ".tsv", ".json", ".txt", ".sh", ".tex", ".bib",
                 ".csv", ".yaml", ".yml", ".svg", ".sty"}
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
PLACEHOLDER_EMAIL_DOMAINS = {"anonymous.example", "example.com", "example.org"}

IDENTITY_TOKENS = [
    b"liucunyu", b"cunyuliu", b"cunyu-liu", b"tylcy", b"houlab", b"1788502323",
    b"/users/", b"zhejiang", "浙江大学".encode("utf-8"),
    b"matpool", b"px2-jcy", b"controlmasters", b"zdlg6y",
]

SANITIZE_RULES = [
    (b"/teams/HoulabData_1788502323/liucunyu/ProxyFunctionGap", b"<CLUSTER_ROOT>/anonymous"),
    (b"/teams/HoulabData_1788502323/USER/ProxyFunctionGap", b"<CLUSTER_ROOT>/anonymous"),
    (b"/home/cunyuliu", b"/home/anonymous"),
    (b"https://github.com/Cunyu-Liu/proxy-function-gap", b"https://anonymous.example/repository"),
    (b"root@px2-jcy.matpool.com", b"anonymous@<CLUSTER_HOST>"),
    (b"px2-jcy.matpool.com", b"<CLUSTER_HOST>"),
    (b"-ZDLg6Y", b"-<CLUSTER_HOST>"),
]

# Scripts that embed identity-detection patterns (the gate audit, this builder and
# its test), release-engineering orchestrators (the submission/readiness finalizers
# and their tests) or cluster-specific SSH launch scripts are curated out of the bundle.
CODE_EXCLUDE = {
    "icml2027_release_gate_audit.py",
    "icml2027_anonymous_bundle.py",
    "icml2027_anonymous_bundle_test.py",
    "e1_submission_finalizer.py",
    "e1_submission_finalizer_test.py",
    "e1_continuation_finalizer.py",
    "e1_continuation_finalizer_test.py",
    "e1_readiness_finalizer.py",
    "e1_readiness_finalizer_test.py",
    "e1_finetune_compact_release.py",
    "e1_finetune_compact_release_test.py",
    "e1_publish_final_release.py",
    "e1_publish_final_release_test.py",
}
FIGURE_CODE_SCRIPT = ("code/Fig31_lora_matched_tail_control.py",
                      "figures/Fig31_lora_matched_tail_control.py")

_SPIDR = "E5_OOD/results/spidr_multiresbind_signal"
_E1 = "E1_强基线/results"
_SUV3 = "E5_OOD/results/suv3_gse301408"
_ALTBB = "E5_OOD/results/ro60_altbg_sensitivity_20261205"
RESULT_SELECTION = [
    ("results/summary.tsv", f"{_E1}/e1_negative_train_overlap_audit/summary.tsv"),
    ("results/multiple_comparison_sensitivity.tsv", f"{_E1}/multiple_comparison_sensitivity.tsv"),
    ("results/e1_finetune_compact_release_test.json", f"{_E1}/e1_finetune_compact_release_test.json"),
    ("results/head_evaluation.json", f"{_SPIDR}/head_evaluation.json"),
    ("results/head_summary.tsv", f"{_SPIDR}/head_summary.tsv"),
    ("results/parnet_summary.tsv", f"{_SPIDR}/parnet_summary.tsv"),
    ("results/region_bootstrap.tsv", f"{_SPIDR}/region_bootstrap.tsv"),
    ("results/region_bootstrap_rinalmo.tsv", f"{_SPIDR}/region_bootstrap_rinalmo.tsv"),
    ("results/spidr_compact_predictions.zip", "manuscript/spidr_compact_predictions.zip"),
    ("results/e1_rnafm_finetune_strict3train_p20/f0_lora_r16_s0/finetune_results.tsv",
     f"{_E1}/e1_rnafm_finetune_strict3train_p20/f0_lora_r16_s0/finetune_results.tsv"),
    ("results/e1_frozen_regression_smoke/modern_config.json", f"{_E1}/e1_frozen_regression_smoke/modern_config.json"),
    ("results/e1_frozen_regression_smoke/modern_results.tsv", f"{_E1}/e1_frozen_regression_smoke/modern_results.tsv"),
    ("results/e1_frozen_matched_pilot20/modern_config.json", f"{_E1}/e1_frozen_matched_pilot20/modern_config.json"),
    ("results/e1_frozen_matched_pilot20/modern_results.tsv", f"{_E1}/e1_frozen_matched_pilot20/modern_results.tsv"),
    ("results/e1_frozen_matched_pilot20/modern_summary.tsv", f"{_E1}/e1_frozen_matched_pilot20/modern_summary.tsv"),
    ("results/e1_frozen_matched_pilot20/paired_comparison.tsv", f"{_E1}/e1_frozen_matched_pilot20/paired_comparison.tsv"),
    ("results/e1_frozen_matched_probe24/lora_seed0_interim_comparison.tsv", f"{_E1}/e1_frozen_matched_probe24/lora_seed0_interim_comparison.tsv"),
    ("results/e1_frozen_matched_probe24/matched_baseline_manifest.json", f"{_E1}/e1_frozen_matched_probe24/matched_baseline_manifest.json"),
    ("results/e1_frozen_matched_probe24/modern_results.tsv", f"{_E1}/e1_frozen_matched_probe24/modern_results.tsv"),
    ("results/e1_frozen_matched_probe_complement/modern_config.json", f"{_E1}/e1_frozen_matched_probe_complement/modern_config.json"),
    ("results/e1_frozen_matched_probe_complement/modern_results.tsv", f"{_E1}/e1_frozen_matched_probe_complement/modern_results.tsv"),
    ("results/e1_frozen_matched_probe_complement/modern_summary.tsv", f"{_E1}/e1_frozen_matched_probe_complement/modern_summary.tsv"),
    ("results/e1_frozen_matched_tail36/effect_summary.tsv", f"{_E1}/e1_frozen_matched_tail36/effect_summary.tsv"),
    ("results/e1_frozen_matched_tail36/modern_config.json", f"{_E1}/e1_frozen_matched_tail36/modern_config.json"),
    ("results/e1_frozen_matched_tail36/modern_results.tsv", f"{_E1}/e1_frozen_matched_tail36/modern_results.tsv"),
    ("results/e1_frozen_matched_tail36/modern_summary.tsv", f"{_E1}/e1_frozen_matched_tail36/modern_summary.tsv"),
    ("results/e1_frozen_matched_tail36/paired_comparison.tsv", f"{_E1}/e1_frozen_matched_tail36/paired_comparison.tsv"),
    ("results/e1_frozen_matched_tail36/protein_summary.tsv", f"{_E1}/e1_frozen_matched_tail36/protein_summary.tsv"),
    ("results/ro60_altbg_sensitivity_20261205/altbg_vs_primary.tsv", f"{_ALTBB}/altbg_vs_primary.tsv"),
    ("results/ro60_altbg_sensitivity_20261205/far/verification.json", f"{_ALTBB}/far/verification.json"),
    ("results/ro60_altbg_sensitivity_20261205/near/verification.json", f"{_ALTBB}/near/verification.json"),
    ("results/ro60_altbg_sensitivity_20261205/reseed/verification.json", f"{_ALTBB}/reseed/verification.json"),
    ("results/suv3_gse301408/bootstrap/bootstrap.tsv", f"{_SUV3}/bootstrap/bootstrap.tsv"),
    ("results/suv3_gse301408/endpoint_tables.json", f"{_SUV3}/endpoint_tables.json"),
    ("results/suv3_gse301408/mirror_audit.json", f"{_SUV3}/mirror_audit.json"),
    ("results/suv3_gse301408/verification.json", f"{_SUV3}/verification.json"),
    ("results/suv3_gse301408/multiresbind/fold_coverage_supv3l1.tsv", f"{_SUV3}/multiresbind/fold_coverage_supv3l1.tsv"),
    ("results/suv3_gse301408/multiresbind/full_internal_external_by_source_supv3l1.tsv", f"{_SUV3}/multiresbind/full_internal_external_by_source_supv3l1.tsv"),
    ("results/suv3_gse301408/multiresbind/full_summary_supv3l1.tsv", f"{_SUV3}/multiresbind/full_summary_supv3l1.tsv"),
    ("results/suv3_gse301408/multiresbind/full_supv3l1.json", f"{_SUV3}/multiresbind/full_supv3l1.json"),
    ("results/suv3_gse301408/multiresbind/g6_supv3l1.json", f"{_SUV3}/multiresbind/g6_supv3l1.json"),
    ("results/suv3_gse301408/multiresbind/verification.json", f"{_SUV3}/multiresbind/verification.json"),
    ("results/suv3_gse301408/multiresbind/gene_bootstrap_10k_supv3l1.json", f"{_SUV3}/multiresbind/gene_bootstrap_10k_supv3l1.json"),
    ("results/suv3_gse301408/multiresbind/gene_bootstrap_10k_supv3l1.tsv", f"{_SUV3}/multiresbind/gene_bootstrap_10k_supv3l1.tsv"),
]
FIGURE_SELECTION = [
    (f"figures/Fig30_spidr_external_models.{ext}", f"figures/Fig30_spidr_external_models.{ext}")
    for ext in ("pdf", "png", "svg")
] + [
    (f"figures/Fig31_lora_matched_tail_control.{ext}", f"figures/Fig31_lora_matched_tail_control.{ext}")
    for ext in ("pdf", "png", "svg")
]
ENVIRONMENT_REPO_REL = "环境锁定_2026-12-05.md"
README_SOURCE_REL = "README.md"

# Optional final LoRA release: included only when both continuation receipts exist
# and report status=passed; otherwise the bundle content is unchanged.
FINAL_RELEASE_DIR = "E1_强基线/results/e1_rnafm_finetune_strict3train_p20"
FINAL_RELEASE_SOURCES = [
    ("results/e1_final_release/receipt.json", f"{FINAL_RELEASE_DIR}/continuation_compact_release_receipt.json"),
    ("results/e1_final_release/verification.json", f"{FINAL_RELEASE_DIR}/continuation_verification.json"),
]


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def is_text(name):
    return any(name.endswith(suffix) for suffix in TEXT_SUFFIXES)


def sanitize_bytes(data):
    counts = {}
    for old, new in SANITIZE_RULES:
        found = data.count(old)
        if found:
            data = data.replace(old, new)
            counts[old.decode("utf-8")] = counts.get(old.decode("utf-8"), 0) + found
    return data, counts


def scan_payload(data, label, hits):
    lowered = data.lower()
    for token in IDENTITY_TOKENS:
        if token in lowered:
            hits.setdefault(token.decode("utf-8", "ignore"), []).append(label)
    if is_text(label):
        text = data.decode("utf-8", errors="ignore")
        for match in EMAIL_RE.finditer(text):
            email = match.group(0)
            domain = email.rsplit("@", 1)[-1].lower()
            local = email.split("@", 1)[0].lower()
            if domain in PLACEHOLDER_EMAIL_DOMAINS or local == "anonymous":
                continue
            hits.setdefault("email", []).append(f"{label}:{email}")
    if label.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            for name in archive.namelist():
                if not name.endswith("/"):
                    scan_payload(archive.read(name), f"{label}:{name}", hits)
    return hits


def scan_archive(data, label):
    hits = {}
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for name in archive.namelist():
            if not name.endswith("/"):
                scan_payload(archive.read(name), f"{label}:{name}", hits)
    return hits


def make_manifest(result_entries):
    lines = []
    for rel in sorted(result_entries):
        lines.append(f"{sha256_bytes(result_entries[rel])}  ./{rel}")
    return ("\n".join(lines) + "\n").encode("utf-8")


def _read_sanitized(path, label, sanitize_totals):
    data = path.read_bytes()
    if is_text(label):
        data, counts = sanitize_bytes(data)
        for key, value in counts.items():
            sanitize_totals[key] = sanitize_totals.get(key, 0) + value
    return data


def final_release_available(repo_root):
    for _, repo_rel in FINAL_RELEASE_SOURCES:
        path = Path(repo_root) / repo_rel
        if not path.is_file():
            return False
        try:
            status = json.loads(path.read_text(encoding="utf-8")).get("status")
        except (json.JSONDecodeError, UnicodeDecodeError, OSError):
            return False
        if status != "passed":
            return False
    return True


def collect_entries(repo_root, source_root):
    repo_root = Path(repo_root)
    source_root = Path(source_root)
    entries = {}
    provenance = []
    sanitize_totals = {}
    missing = []

    code_dir = repo_root / "code_rareseq"
    for path in sorted(code_dir.glob("*.py")):
        if path.name in CODE_EXCLUDE:
            continue
        rel = f"code/{path.name}"
        entries[rel] = _read_sanitized(path, rel, sanitize_totals)
        provenance.append({"bundle": rel, "source": f"repo:code_rareseq/{path.name}"})
    fig_bundle, fig_repo = FIGURE_CODE_SCRIPT
    fig_path = repo_root / fig_repo
    if fig_path.is_file():
        entries[fig_bundle] = _read_sanitized(fig_path, fig_bundle, sanitize_totals)
        provenance.append({"bundle": fig_bundle, "source": f"repo:{fig_repo}"})
    else:
        missing.append(fig_repo)

    result_entries = {}
    for bundle_rel, repo_rel in RESULT_SELECTION:
        path = repo_root / repo_rel
        if not path.is_file():
            missing.append(repo_rel)
            continue
        data = _read_sanitized(path, bundle_rel, sanitize_totals)
        result_entries[bundle_rel[len("results/"):]] = data
        entries[bundle_rel] = data
        provenance.append({"bundle": bundle_rel, "source": f"repo:{repo_rel}"})
    for bundle_rel, repo_rel in FIGURE_SELECTION:
        path = repo_root / repo_rel
        if not path.is_file():
            missing.append(repo_rel)
            continue
        entries[bundle_rel] = _read_sanitized(path, bundle_rel, sanitize_totals)
        provenance.append({"bundle": bundle_rel, "source": f"repo:{repo_rel}"})

    final_release_included = final_release_available(repo_root)
    if final_release_included:
        for bundle_rel, repo_rel in FINAL_RELEASE_SOURCES:
            path = repo_root / repo_rel
            data = _read_sanitized(path, bundle_rel, sanitize_totals)
            result_entries[bundle_rel[len("results/"):]] = data
            entries[bundle_rel] = data
            provenance.append({"bundle": bundle_rel, "source": f"repo:{repo_rel}",
                               "conditional": "final_lora_release"})

    env_path = repo_root / ENVIRONMENT_REPO_REL
    if not env_path.is_file():
        env_path = source_root / "ENVIRONMENT.md"
    if env_path.is_file():
        entries["ENVIRONMENT.md"] = _read_sanitized(env_path, "ENVIRONMENT.md", sanitize_totals)
        provenance.append({"bundle": "ENVIRONMENT.md", "source": str(env_path)})
    else:
        missing.append(ENVIRONMENT_REPO_REL)
    readme_path = source_root / README_SOURCE_REL
    if readme_path.is_file():
        entries["README.md"] = _read_sanitized(readme_path, "README.md", sanitize_totals)
        provenance.append({"bundle": "README.md", "source": f"source:{README_SOURCE_REL}"})
    else:
        missing.append(f"source:{README_SOURCE_REL}")

    if missing:
        raise FileNotFoundError("missing bundle sources: " + ", ".join(sorted(missing)))

    manifest = make_manifest(result_entries)
    entries["results/MANIFEST.sha256"] = manifest
    provenance.append({"bundle": "results/MANIFEST.sha256", "source": "generated"})
    return entries, provenance, sanitize_totals, len(result_entries), final_release_included


def _arc(name):
    return f"{BUNDLE_ROOT}/{name}"


def _dir_names(file_names):
    dirs = set()
    for name in file_names:
        parts = name.split("/")
        for index in range(1, len(parts)):
            dirs.add("/".join(parts[:index]) + "/")
    return dirs


def write_deterministic_zip(entries, output):
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    arc_entries = {_arc(name): data for name, data in entries.items()}
    names = sorted(set(arc_entries) | _dir_names(arc_entries))
    with zipfile.ZipFile(output, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for name in names:
            info = zipfile.ZipInfo(name, date_time=FIXED_DATE_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 3
            if name.endswith("/"):
                info.external_attr = (0o755 << 16) | 0x10
                archive.writestr(info, b"")
            else:
                info.external_attr = 0o644 << 16
                archive.writestr(info, arc_entries[name])
    return output


def verify_archive(output, entries):
    problems = []
    with zipfile.ZipFile(output) as archive:
        names = archive.namelist()
        if names != sorted(names):
            problems.append("entries are not sorted")
        for info in archive.infolist():
            if info.date_time != FIXED_DATE_TIME:
                problems.append(f"non-fixed timestamp: {info.filename}")
        for name, data in entries.items():
            arc = _arc(name)
            if arc not in names:
                problems.append(f"missing entry: {arc}")
            elif archive.read(arc) != data:
                problems.append(f"content mismatch: {arc}")
        py_errors = []
        for name in names:
            if name.endswith(".py"):
                try:
                    ast.parse(archive.read(name).decode("utf-8"))
                except SyntaxError as exc:
                    py_errors.append({"file": name, "error": str(exc)})
    return problems, py_errors


def build_bundle(repo_root, source_root, output, receipt_path=None, force=False):
    repo_root = Path(repo_root).resolve()
    source_root = Path(source_root).resolve()
    output = Path(output).resolve()
    if receipt_path is None:
        receipt_path = output.with_name(output.stem + "_receipt.json")
    receipt_path = Path(receipt_path).resolve()
    frozen = (repo_root / FROZEN_MANUSCRIPT_ZIP).resolve()
    if output == frozen:
        raise ValueError(f"refusing to target the frozen manuscript bundle: {output}")
    if not force:
        for path in (output, receipt_path):
            if path.exists():
                raise FileExistsError(f"output exists (use --force to overwrite): {path}")

    entries, provenance, sanitize_totals, result_count, final_release_included = collect_entries(repo_root, source_root)
    hits = {}
    for name in sorted(entries):
        scan_payload(entries[name], name, hits)
    write_deterministic_zip(entries, output)
    problems, py_errors = verify_archive(output, entries)
    archive_hits = scan_archive(output.read_bytes(), output.name)
    for key, value in archive_hits.items():
        hits.setdefault(key, []).extend(value)

    head = subprocess.run(["git", "-C", str(repo_root), "rev-parse", "HEAD"],
                          capture_output=True, text=True)
    repo_head = head.stdout.strip() if head.returncode == 0 else None
    file_names = [n for n in entries]
    passed = not hits and not problems and not py_errors
    receipt = {
        "status": "passed" if passed else "failed",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "repo_root": str(repo_root),
        "source_root": str(source_root),
        "output": str(output),
        "repo_head": repo_head,
        "bundle_script_sha256": sha256_file(Path(__file__).resolve()),
        "bundle_root": BUNDLE_ROOT,
        "fixed_date_time": list(FIXED_DATE_TIME),
        "output_sha256": sha256_file(output),
        "entries_including_dirs": len(entries) + len(_dir_names({_arc(n) for n in entries})),
        "files": len(file_names),
        "code_files": len([n for n in file_names if n.startswith("code/")]),
        "result_files": result_count,
        "figure_files": len([n for n in file_names if n.startswith("figures/")]),
        "doc_files": len([n for n in file_names if n in ("README.md", "ENVIRONMENT.md")]),
        "manifest_entries": result_count,
        "final_release_included": final_release_included,
        "manifest_sha256": sha256_bytes(entries["results/MANIFEST.sha256"]),
        "sanitize_replacements": sanitize_totals,
        "identity_scan": {"passed": not hits, "hits": hits,
                          "tokens": [t.decode("utf-8", "ignore") for t in IDENTITY_TOKENS]},
        "archive_problems": problems,
        "python_syntax_errors": py_errors,
        "determinism": {"sorted_entries": True, "fixed_timestamp": True},
        "code_exclude": sorted(CODE_EXCLUDE),
        "provenance": provenance,
    }
    receipt_path.parent.mkdir(parents=True, exist_ok=True)
    receipt_path.write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n")
    return receipt


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repo-root", type=Path, default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--source", type=Path, default=None,
                        help="anonymous source tree (default: <repo-root>/../artifacts/icml2027_anonymous)")
    parser.add_argument("--output", type=Path, default=None,
                        help=f"output zip (default: <repo-root>/{DEFAULT_OUTPUT_REL})")
    parser.add_argument("--receipt", type=Path, default=None)
    parser.add_argument("--force", action="store_true", help="overwrite existing output/receipt")
    args = parser.parse_args()
    repo_root = args.repo_root.resolve()
    source_root = (args.source or (repo_root / DEFAULT_SOURCE_REL)).resolve()
    output = (args.output or (repo_root / DEFAULT_OUTPUT_REL)).resolve()
    receipt = build_bundle(repo_root, source_root, output, args.receipt, args.force)
    print(json.dumps({
        "status": receipt["status"],
        "output": receipt["output"],
        "output_sha256": receipt["output_sha256"],
        "entries_including_dirs": receipt["entries_including_dirs"],
        "files": receipt["files"],
        "code_files": receipt["code_files"],
        "result_files": receipt["result_files"],
        "identity_scan_passed": receipt["identity_scan"]["passed"],
        "identity_hits": receipt["identity_scan"]["hits"],
        "sanitize_replacements": receipt["sanitize_replacements"],
        "archive_problems": receipt["archive_problems"],
        "python_syntax_errors": receipt["python_syntax_errors"],
        "receipt": str(output.with_name(output.stem + "_receipt.json")) if args.receipt is None else str(args.receipt),
    }, indent=2, ensure_ascii=False))
    if receipt["status"] != "passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()