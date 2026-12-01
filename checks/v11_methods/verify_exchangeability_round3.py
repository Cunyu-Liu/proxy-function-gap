#!/usr/bin/env python3
"""Round-3 verification of the exchangeability note: deterministic re-run of the
main MC and the normrank addendum (byte-equal JSON values), audit recomputation
from the delivered cluster npz, appendix byte guard, protocol hash guards,
cap-regime cross-checks."""
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
ROOT = TEAMS / "paper1_exchangeability_note_v1"
import run_exchangeability_audit as M
import run_exchangeability_normrank as N

checks, failures = [], []


def check(name, ok, detail=""):
    checks.append(name)
    if not ok:
        failures.append({"check": name, "detail": str(detail)})


def sha256(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    M.assert_protocol()
    cs = json.loads((ROOT / "cluster_structure.json").read_text())["surfaces"]
    mc = json.loads((ROOT / "results/mc_results.json").read_text())
    audit = json.loads((ROOT / "results/audit.json").read_text())
    add = json.loads((ROOT / "results/normrank_addendum.json").read_text())
    # appendix byte guard
    man = json.loads((ROOT / "input_manifest.json").read_text())
    for p, h in man.items():
        check(f"manifest[{Path(p).name}]", sha256(p) == h)
    check("parent_protocol_hash", sha256(HERE / "exchangeability_note_frozen_protocol.json")
          == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    check("addendum_protocol_hash", sha256(HERE / "exchangeability_normrank_addendum_protocol.json")
          == (ROOT / "protocol/normrank_addendum_sha256.txt").read_text().strip())
    check("addendum_parent_ref", add["parent_protocol_sha256"]
          == (ROOT / "protocol/protocol_sha256.txt").read_text().strip())
    # audit recomputation from delivered npz
    for s in M.SURFACES:
        z = np.load(ROOT / f"{s}_clusters.npz")
        for part in ("dev", "test"):
            cl = z[f"{part}_cluster"]
            u, c = np.unique(cl, return_counts=True)
            check(f"npz_audit[{s}].{part}.n_clusters", int(len(u)) == audit["surfaces"][s][part]["n_clusters"])
            check(f"npz_audit[{s}].{part}.n_rows", int(c.sum()) == audit["surfaces"][s][part]["n_rows"])
            check(f"npz_audit[{s}].{part}.max_share", abs(float(c.max() / c.sum())
                  - audit["surfaces"][s][part]["max_row_share"]) < 1e-12)
        dh, th = Counter(), Counter()
        for v in np.unique(z["dev_cluster"], return_counts=True)[1]:
            dh[int(v)] += int(v)
        for v in np.unique(z["test_cluster"], return_counts=True)[1]:
            th[int(v)] += int(v)
        nd, nt = sum(dh.values()), sum(th.values())
        tv = 0.5 * sum(abs(dh.get(k, 0) / nd - th.get(k, 0) / nt) for k in set(dh) | set(th))
        check(f"tv_recompute[{s}]", abs(tv - audit["surfaces"][s]["tv_row_size_distribution"]) < 1e-12)
    # deterministic MC re-run (same seeds => exact equality)
    for idx, s in enumerate(M.SURFACES):
        sd = M.sizes_to_array(cs[s]["dev_sizes"])
        st = M.sizes_to_array(cs[s]["test_sizes"])
        rerun = M.mc_surface(sd, st, idx)
        check(f"mc_deterministic[{s}]", rerun == mc[s], (rerun, mc[s]))
        print(s, "deterministic re-run equal:", rerun == mc[s], flush=True)
    # cap-regime cross-check: cluster-level m_cl < 19 => cap frequency 1
    for s in M.SURFACES:
        c_dev = cs[s]["dev"]["n_clusters"]
        m_cl = math.ceil(0.1 * c_dev)
        if m_cl < 19:
            check(f"cap_cluster[{s}]", mc[s]["R3_cluster_observed"]["cap_frequency"] == 1.0
                  and mc[s]["R2_cluster_equal"]["cap_frequency"] == 1.0, s)
    # addendum deterministic re-run
    for idx, s in enumerate(M.SURFACES):
        sd = M.sizes_to_array(cs[s]["dev_sizes"])
        st = M.sizes_to_array(cs[s]["test_sizes"])
        s1, s2, s3 = np.random.SeedSequence(N.SEED_BASE + idx).spawn(3)
        rng1, rng2, rng3 = (np.random.default_rng(x) for x in (s1, s2, s3))
        acc = {k: [0, 0, 0.0] for k in ("N1_frac_iid", "N2_frac_cluster_observed", "N3_frac_cluster_equal")}
        for _ in range(M.TRIALS):
            yd, sd_, _ = M.gen_pool(sd, 0.0, rng1)
            yt, st_, _ = M.gen_pool(st, 0.0, rng1)
            cov, cap, nom = N.frac_coverage(yd, sd_, yt, st_, rng1)
            a = acc["N1_frac_iid"]; a[0] += cov; a[1] += cap; a[2] += nom
        for _ in range(M.TRIALS):
            yd, sd_, _ = M.gen_pool(sd, 1.0, rng2)
            yt, st_, _ = M.gen_pool(st, 1.0, rng2)
            cov, cap, nom = N.frac_coverage(yd, sd_, yt, st_, rng2)
            a = acc["N2_frac_cluster_observed"]; a[0] += cov; a[1] += cap; a[2] += nom
        for _ in range(M.TRIALS):
            yd, sd_, _ = M.gen_pool(sd, 1.0, rng3)
            yt, st_, _ = M.gen_pool(sd, 1.0, rng3)
            cov, cap, nom = N.frac_coverage(yd, sd_, yt, st_, rng3)
            a = acc["N3_frac_cluster_equal"]; a[0] += cov; a[1] += cap; a[2] += nom
        rerun = {k: {"coverage": a[0] / M.TRIALS, "cap_frequency": a[1] / M.TRIALS,
                     "nominal": a[2] / M.TRIALS} for k, a in acc.items()}
        check(f"addendum_deterministic[{s}]", rerun == add["regimes"][s], (rerun, add["regimes"][s]))
        print(s, "addendum re-run equal:", rerun == add["regimes"][s], flush=True)
    out = {"round": 3, "n_checks": len(checks), "n_fail": len(failures), "failures": failures}
    (ROOT / "results/round3_results.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps({k: out[k] for k in ("n_checks", "n_fail")}))
    if failures:
        print(json.dumps(failures[:10], indent=1))


if __name__ == "__main__":
    main()