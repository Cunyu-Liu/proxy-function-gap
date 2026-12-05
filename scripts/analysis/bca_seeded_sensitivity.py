#!/usr/bin/env python3
"""BC/BCa-approx sensitivity on frozen 200-seed cluster-bootstrap distributions."""
import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "deliverables/reports/docs/bca_cluster_sensitivity_20261205"


def interval(boot, theta):
    boot = np.asarray(boot, dtype=float)
    p = float(np.mean(boot < theta))
    p = min(max(p, 1 / (len(boot) + 1)), len(boot) / (len(boot) + 1))
    z0 = float(norm.ppf(p))
    d = float(boot.mean()) - boot
    denom = float(np.sum(d ** 2))
    acc = float(np.sum(d ** 3) / (6 * denom ** 1.5)) if denom > 0 else 0.0
    result = {
        "theta": float(theta),
        "percentile_ci95": np.quantile(boot, [0.025, 0.975]).tolist(),
        "z0": z0,
        "acceleration_bootstrap_approx": acc,
    }
    for name, use_acc in (("bc_ci95", False), ("bca_approx_ci95", True)):
        qs = []
        for alpha in (0.025, 0.975):
            z = float(norm.ppf(alpha))
            adjusted = z0 + (z0 + z) / (1 - acc * (z0 + z)) if use_acc else z0 + z
            qs.append(float(norm.cdf(adjusted)))
        result[name] = np.quantile(boot, qs).tolist()
    for key in ("percentile_ci95", "bc_ci95", "bca_approx_ci95"):
        lo, hi = result[key]
        result[key.replace("_ci95", "_contains_point")] = bool(lo <= theta <= hi)
    return result


def main():
    specs = [
        ("etis", ROOT / ".pool_staging/etis_staging/round3/etis_boot.npz", {
            "ridge_minus_random": ("reg_ridge", "reg_random", "boot_ridge", "boot_random"),
            "cnn_minus_random": ("reg_cnn", "reg_random", "boot_cnn", "boot_random"),
            "ridge_minus_cnn": ("reg_ridge", "reg_cnn", "boot_ridge", "boot_cnn"),
        }),
        ("gb1", ROOT / ".pool_staging/rgs_v3_staging/results/boot/scenario_gb1.npz", {
            "fallback_minus_proxy": ("reg_fallback", "reg_proxy", "boot_fallback", "boot_proxy"),
            "fallback_minus_random": ("reg_fallback", "reg_random", "boot_fallback", "boot_random"),
            "proxy_minus_random": ("reg_proxy", "reg_random", "boot_proxy", "boot_random"),
        }),
    ]
    results = []
    for surface, path, contrasts in specs:
        with np.load(path) as z:
            rows = []
            for name, (ra, rb, ba, bb) in contrasts.items():
                theta = float(z[ra].mean() - z[rb].mean())
                rows.append({"contrast": name, **interval(z[ba] - z[bb], theta)})
        results.append({"surface": surface, "contrasts": rows})
    out = {"nature": "retrospective interval sensitivity on frozen 5000 cluster-bootstrap distributions; BCa acceleration estimated from bootstrap distribution, not jackknife", "results": results}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "seeded_summary.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
