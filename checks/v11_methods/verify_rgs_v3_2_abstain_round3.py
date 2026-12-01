#!/usr/bin/env python3
"""RGS v3.2 abstain — Round-3 verification (local macOS, third independent path).
Hypergeometric sf via upward log-recurrence + fsum (no scipy, no comb sums);
Spearman via itertools.groupby average ranks + computational-form Pearson (fsum);
R^2 via fsum. Cross-artifact counts, disclosure guards, local input hash guards.
"""
import json, hashlib, math, os, sys
from itertools import groupby
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # .pool_staging
R3 = os.path.join(HERE, "r3_inputs")
RES = os.path.join(HERE, "results")
PROTO_SHA = "258ce3154864dba94b92c701e1b439fd709a2a75b5a43f74fd817ee33e4581c2"
FLOOR = 0.05
checks = []

def ck(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print("FAIL", name, detail, flush=True)

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

proto = json.load(open(os.path.join(HERE, "rgs_v3_2_abstain_frozen_protocol.json")))
ck("protocol_sha_local", sha(os.path.join(HERE, "rgs_v3_2_abstain_frozen_protocol.json")) == PROTO_SHA)
summ = json.load(open(os.path.join(RES, "summary.json")))
devs = json.load(open(os.path.join(RES, "dev_stats.json")))["surfaces"]
ga_frozen = json.load(open(os.path.join(ROOT, "rgs_v31_staging/audit/gate_audit.json")))["surfaces"]

# local input hash guards (fetched copies must equal frozen remote hashes)
local_map = {}
for s in ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden", "cao_pc3",
          "gse349290", "gse304851_gck", "scenario_gb1", "scenario_gfp", "scenario_aav9",
          "cao_pc3_upgrade", "gba1_esm", "rad51d_esm"]:
    local_map["/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_rgs_v3/results/frames/" + s + ".npz"] = \
        os.path.join(R3, "paper1_rgs_v3/results/frames", s + ".npz")
local_map["/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_hek_n50_v3/results/all_scores.tsv.gz"] = \
    os.path.join(R3, "paper1_hek_n50_v3/results/all_scores.tsv.gz")
local_map["/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_hek_n50_v4/results/gate_audit.json"] = \
    os.path.join(R3, "paper1_hek_n50_v4/results/gate_audit.json")
local_map["/teams/HoulabData_1788502323/liucunyu/proxy_function_gap/paper1_hek_n50_v4/results/summary.json"] = \
    os.path.join(R3, "paper1_hek_n50_v4/results/summary.json")
for rp, lp in local_map.items():
    ck("local_hash:" + os.path.basename(lp), sha(lp) == proto["inputs_sha256"][rp])

# ---------- third-path statistics ----------
def sf_recurrence(N, k, h):
    """P(X>=h), X~Hypergeom(N,K=k,n=k); log pmf(h) by products, upward ratio recurrence."""
    if h <= 0:
        return 1.0
    if h > k:
        return 0.0
    # log pmf(0) = sum log((N-k-j)/(N-j)), j=0..k-1
    lp0 = math.fsum(math.log(N - k - j) - math.log(N - j) for j in range(k))
    # log pmf(h) = lp0 + sum_{i=0}^{h-1} log((k-i)^2/((i+1)(N-2k+i+1)))
    lph = lp0 + math.fsum(2 * math.log(k - i) - math.log(i + 1) - math.log(N - 2 * k + i + 1)
                          for i in range(h))
    if lph < -745:
        return 0.0
    term = math.exp(lph)
    total = term
    i = h
    while i < k:
        ratio = (k - i) * (k - i) / ((i + 1) * (N - 2 * k + i + 1))
        term *= ratio
        total += term
        i += 1
        if term == 0.0:
            break
    return total

def avg_ranks_gb(v):
    n = len(v)
    order = sorted(range(n), key=lambda i: v[i])
    ranks = [0.0] * n
    pos = 0
    for _, grp in groupby(order, key=lambda i: v[i]):
        idx = list(grp)
        r = (pos + (pos + len(idx) - 1)) / 2.0 + 1.0
        for i in idx:
            ranks[i] = r
        pos += len(idx)
    return ranks

def pearson_comp(a, b):
    n = len(a)
    sa = math.fsum(a); sb = math.fsum(b)
    sab = math.fsum(x * y for x, y in zip(a, b))
    sa2 = math.fsum(x * x for x in a); sb2 = math.fsum(y * y for y in b)
    num = n * sab - sa * sb
    den = math.sqrt((n * sa2 - sa * sa) * (n * sb2 - sb * sb))
    return num / den if den > 0 else float("nan")

def rho3(y, s):
    return pearson_comp(avg_ranks_gb(list(y)), avg_ranks_gb(list(s)))

def r2_3(y, s):
    my = math.fsum(y) / len(y)
    return 1.0 - math.fsum((a - b) ** 2 for a, b in zip(y, s)) / math.fsum((a - my) ** 2 for a in y)

def recall3(y, s, ids, guard):
    n = len(y); k = max(3, math.ceil(0.1 * n))
    if guard:
        key_s = lambda i: (-round(float(s[i]), 9), str(ids[i]), i)
        key_y = lambda i: (-float(y[i]), str(ids[i]), i)
    else:
        key_s = lambda i: -float(s[i])
        key_y = lambda i: -float(y[i])
    po = sorted(range(n), key=key_s)[:k]
    lo = sorted(range(n), key=key_y)[:k]
    return len(set(po) & set(lo)), k

def deg3(s):
    c = {}
    for v in s:
        r = round(float(v), 9)
        c[r] = c.get(r, 0) + 1
    mx = max(c.values())
    return mx / len(s) >= 0.5, mx / len(s)

def close(a, b, tol=1e-9):
    if a == b:
        return True
    if isinstance(a, float) and isinstance(b, float):
        if math.isnan(a) and math.isnan(b):
            return True
        return abs(a - b) <= tol * max(1.0, abs(a), abs(b))
    return False

def pclose(a, b):
    if a == b:
        return True
    if a == 0.0 or b == 0.0:
        return abs(a - b) < 1e-300
    return abs(a - b) <= 1e-6 * max(abs(a), abs(b))

redec = {}
V31 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
       "cao_pc3", "gse349290", "gse304851_gck", "scenario_gb1", "scenario_gfp",
       "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm",
       "gck_missense_esm", "rbm20_splice_esm"]
for s in V31:
    if s in ("gck_missense_esm", "rbm20_splice_esm"):
        fp = os.path.join(ROOT, "rgs_v31_staging/results/frames", s + ".npz")
    else:
        fp = os.path.join(R3, "paper1_rgs_v3/results/frames", s + ".npz")
    z = np.load(fp, allow_pickle=True)
    y = [float(v) for v in z["dev_label"]]; ids = list(z["dev_id"])
    g = ga_frozen[s]
    n_nondeg = sum(0 if g["degeneracy_" + a]["degenerate"] else 1 for a in ("primary", "fallback"))
    alpha = 0.05 / n_nondeg
    any_sig = False
    for a in ("primary", "fallback"):
        sv = [float(v) for v in z["dev_" + a]]
        deg, frac = deg3(sv)
        st = devs[s]["arms"][a]
        ck(f"{s}.{a}.deg", deg == g["degeneracy_" + a]["degenerate"])
        if deg:
            ck(f"{s}.{a}.no_signal", st["signal"] is False)
            continue
        h, k = recall3(y, sv, ids, False)
        hg, _ = recall3(y, sv, ids, True)
        ck(f"{s}.{a}.hits", h == st["hits"] and hg == st["hits_guard"] and k == st["k"])
        p = sf_recurrence(len(y), k, h)
        pg = sf_recurrence(len(y), k, hg)
        ck(f"{s}.{a}.p", pclose(p, st["p_canonical"]), (p, st["p_canonical"]))
        ck(f"{s}.{a}.pg", pclose(pg, st["p_guard"]), (pg, st["p_guard"]))
        r2 = r2_3(y, sv); rho = rho3(y, sv)
        ck(f"{s}.{a}.r2", close(r2, st["r2_raw"], 1e-9))
        ck(f"{s}.{a}.rho", close(rho, st["rho"], 1e-9))
        sig = bool((p < alpha and pg < alpha) or r2 >= FLOOR or rho * rho >= FLOOR)
        ck(f"{s}.{a}.signal", sig == st["signal"])
        any_sig = any_sig or sig
    redec[s] = "deploy" if any_sig else "abstain"
    ck(f"{s}.decision", redec[s] == devs[s]["decision"])

# HEK v4
sc = pd.read_csv(os.path.join(R3, "paper1_hek_n50_v3/results/all_scores.tsv.gz"),
                 sep="\t", float_precision="round_trip")
dev = sc[sc["split"] == "dev"]
y = [float(v) for v in dev["label"]]; ids = list(dev["id"].astype(str))
g4 = json.load(open(os.path.join(R3, "paper1_hek_n50_v4/results/gate_audit.json")))
HEK = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly", "ensemble_fallback"]
degs = {a: deg3([float(v) for v in dev[a]]) for a in HEK}
alpha = 0.05 / sum(0 if degs[a][0] else 1 for a in HEK)
any_sig = False; hek025 = {}
for a in HEK:
    st = devs["hek_n50_v4"]["arms"][a]
    if degs[a][0]:
        hek025[a] = False
        continue
    sv = [float(v) for v in dev[a]]
    h, k = recall3(y, sv, ids, False)
    hg, _ = recall3(y, sv, ids, True)
    ck(f"hek.{a}.anchor", close(h / k, g4["arms"][a]["dev_tail_recall"], 1e-9))
    p = sf_recurrence(len(y), k, h); pg = sf_recurrence(len(y), k, hg)
    ck(f"hek.{a}.p", pclose(p, st["p_canonical"]) and pclose(pg, st["p_guard"]))
    r2 = r2_3(y, sv); rho = rho3(y, sv)
    ck(f"hek.{a}.fit", close(r2, st["r2_raw"], 1e-9) and close(rho, st["rho"], 1e-9))
    sig = bool((p < alpha and pg < alpha) or r2 >= FLOOR or rho * rho >= FLOOR)
    ck(f"hek.{a}.signal", sig == st["signal"])
    any_sig = any_sig or sig
    hek025[a] = bool((p < 0.025 and pg < 0.025) or r2 >= FLOOR or rho * rho >= FLOOR)
redec["hek_n50_v4"] = "deploy" if any_sig else "abstain"
ck("hek.decision", redec["hek_n50_v4"] == devs["hek_n50_v4"]["decision"])
ck("hek.S4", ("deploy" if any(hek025.values()) else "abstain")
   == summ["sensitivities"]["S4_hek_alpha_025"]["decision"])

# eTIS
ze = np.load(os.path.join(ROOT, "etis_staging/round3/scores_all.npz"), allow_pickle=True)
m = ze["split"] == "dev"
y = [float(v) for v in ze["label"][m]]; ids = list(ze["id"][m])
ge = json.load(open(os.path.join(ROOT, "etis_staging/round3/gate_audit.json")))
any_sig = False
for a, nm, col in (("primary", "cnn", "s_cnn_raw"), ("fallback", "ridge", "s_ridge_raw")):
    sv = [float(v) for v in ze[col][m]]
    st = devs["etis_tie"]["arms"][a]
    h, k = recall3(y, sv, ids, False)
    hg, _ = recall3(y, sv, ids, True)
    ck(f"etis.{a}.anchor", close(h / k, ge["dev_tail_recall"][nm], 1e-12))
    p = sf_recurrence(len(y), k, h); pg = sf_recurrence(len(y), k, hg)
    ck(f"etis.{a}.p", pclose(p, st["p_canonical"]) and pclose(pg, st["p_guard"]))
    r2 = r2_3(y, sv); rho = rho3(y, sv)
    ck(f"etis.{a}.fit", close(r2, st["r2_raw"], 1e-9) and close(rho, st["rho"], 1e-9))
    sig = bool((p < 0.025 and pg < 0.025) or r2 >= FLOOR or rho * rho >= FLOOR)
    ck(f"etis.{a}.signal", sig == st["signal"])
    any_sig = any_sig or sig
redec["etis_tie"] = "deploy" if any_sig else "abstain"
ck("etis.decision", redec["etis_tie"] == devs["etis_tie"]["decision"])

# test numbers from local frozen copies
def pv(c):
    return c.get("p", c.get("p_two_sided_sign"))
def sg(c):
    return bool(c["ci95"][1] < 0 and pv(c) < 0.05)
rows = {r["surface"]: r for r in summ["rows"]}
for s in V31:
    sj = json.load(open(os.path.join(ROOT, "rgs_v31_staging/results", s + ".json")))
    c = sj["contrasts"]["rgs_v31_minus_random"]
    r = rows[s]
    ck(f"{s}.test", r["test_delta"] == c["delta"] and r["test_p"] == pv(c)
       and r["test_significant"] == sg(c))
h4 = json.load(open(os.path.join(R3, "paper1_hek_n50_v4/results/summary.json")))
c = h4["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]
ck("hek.test", rows["hek_n50_v4"]["test_p"] == pv(c) and rows["hek_n50_v4"]["test_significant"] == sg(c))
he = json.load(open(os.path.join(ROOT, "etis_staging/round3/summary.json")))
c = he["contrasts"]["rgs_minus_random"]
ck("etis.test", rows["etis_tie"]["test_p"] == pv(c) and rows["etis_tie"]["test_significant"] == sg(c))

# S2 / S3 local
ca = json.load(open(os.path.join(ROOT, "gse349290_v2_staging/results/cnn_audit.json")))
ra = json.load(open(os.path.join(ROOT, "gse349290_v2_staging/results/ridge_audit.json")))
s2 = summ["sensitivities"]["S2_gse349290_v2"]
ck("S2", s2["cnn_inner_val_r2"] == ca["inner_configs"][ca["selected_config"]]["val_r2"]
   and s2["ridge_inner_val_r2"] == ra["selected_val_r2"]
   and s2["decision"] == ("deploy" if max(s2["cnn_inner_val_r2"], s2["ridge_inner_val_r2"]) >= FLOOR
                          else "abstain"))
zr = np.load(os.path.join(ROOT, "rbm20_splice_v2_staging/round3_data/splice_test_scores.npz"),
             allow_pickle=True)
yr = [float(v) for v in zr["dev_labels"]]; idr = list(zr["dev_ids"])
sv = [float(v) for v in zr["s_esm_dev"]]
h, k = recall3(yr, sv, idr, False)
hg, _ = recall3(yr, sv, idr, True)
p = sf_recurrence(len(yr), k, h); pg = sf_recurrence(len(yr), k, hg)
r2 = r2_3(yr, sv); rho = rho3(yr, sv)
s3 = summ["sensitivities"]["S3_rbm20_splice_v2"]
ck("S3.stats", pclose(p, s3["esm_dev"]["p_canonical"]) and close(r2, s3["esm_dev"]["r2_raw"], 1e-9)
   and close(rho, s3["esm_dev"]["rho"], 1e-9))
sig3 = bool((p < 0.05 and pg < 0.05) or r2 >= FLOOR or rho * rho >= FLOOR)
ck("S3.decision", s3["decision"] == ("deploy" if sig3 else "abstain"))

# counts / goal / disclosures
cands = proto["surface_set"]["candidates"]
dep = [s for s in cands if redec[s] == "deploy"]
abs_ = [s for s in cands if redec[s] == "abstain"]
ck("counts", summ["n_deployed"] == len(dep) and summ["n_abstained"] == len(abs_)
   and sorted(dep) == sorted(summ["deployed_surfaces"]))
allsig = all(rows[s]["test_significant"] for s in dep)
goal = allsig and redec["gse349290"] == "abstain" and redec["rbm20_splice_esm"] == "abstain"
ck("goal", summ["goal_met"] == goal and summ["all_deployed_significant"] == allsig)
ck("costs", sorted(c["surface"] for c in summ["abstained_significant_costs"])
   == sorted(s for s in abs_ if rows[s]["test_significant"]))
ck("disclosure_nonblind", "NOT a blind test" in summ["nature"])
ck("disclosure_legacy", any(r["role"] == "legacy_reference" and r["surface"] == "cao_pc3"
                            for r in summ["rows"]))
ck("disclosure_calibers", len(summ["disclosures"]) == 4)
ck("n_candidates", summ["n_candidates"] == 16 and len(summ["rows"]) == 17)
ck("S1_flag", summ["sensitivities"]["S1_legacy_cao_pc3_as_candidate"]["deployed_null_if_counted"] is True)

npass = sum(1 for c in checks if c["pass"])
res = {"round": 3, "n_checks": len(checks), "n_pass": npass,
       "n_fail": len(checks) - npass, "pass": npass == len(checks), "checks": checks}
json.dump(res, open(os.path.join(RES, "round3_results.json"), "w"), indent=1)
print("ROUND3: %d checks, %d pass, %d fail" % (len(checks), npass, len(checks) - npass), flush=True)
sys.exit(0 if res["pass"] else 1)