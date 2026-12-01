#!/usr/bin/env python3
"""RGS v3.2 abstain — Round-2 independent verification (remote Linux).
Independent implementations: Counter degeneracy, Python sorted recall,
exact hypergeometric sf via integer comb sums AND lgamma logsumexp,
dict-average-rank Spearman, manual R^2. Plus deterministic byte-identical re-run.
"""
import json, hashlib, math, os, subprocess, sys
from collections import Counter
import numpy as np
import pandas as pd

R = "/teams/HoulabData_1788502323/liucunyu/proxy_function_gap"
REPO = "/home/proxy-function-gap"
OUT = R + "/paper1_rgs_v3_2_abstain"
PROTO = REPO + "/checks/v11_methods/rgs_v3_2_abstain_frozen_protocol.json"
PROTO_SHA = "258ce3154864dba94b92c701e1b439fd709a2a75b5a43f74fd817ee33e4581c2"
FLOOR = 0.05
checks = []

def ck(name, ok, detail=""):
    checks.append({"check": name, "pass": bool(ok), "detail": detail})
    if not ok:
        print("FAIL", name, detail, flush=True)

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

proto = json.load(open(PROTO))
ck("protocol_sha", sha(PROTO) == PROTO_SHA)
for p, h in proto["inputs_sha256"].items():
    ck("input_hash:" + p.split("/")[-1], sha(p) == h)

summ = json.load(open(OUT + "/results/summary.json"))
devs = json.load(open(OUT + "/results/dev_stats.json"))["surfaces"]
ga_frozen = json.load(open(R + "/paper1_rgs_v3/v3_1/audit/gate_audit.json"))["surfaces"]

# ---- independent statistics ----
def sf_int(N, k, h):
    # P(X>=h), X~Hypergeom(N,K=k,n=k); exact integer sum
    if h <= 0:
        return 1.0
    if h > k:
        return 0.0
    den = math.comb(N, k)
    num = 0
    for i in range(h, k + 1):
        if k - i > N - k:
            continue
        num += math.comb(k, i) * math.comb(N - k, k - i)
    return num / den

def sf_lgamma(N, k, h):
    if h <= 0:
        return 1.0
    if h > k:
        return 0.0
    lg = math.lgamma
    logden = lg(N + 1) - lg(k + 1) - lg(N - k + 1)
    terms = []
    for i in range(h, k + 1):
        if k - i > N - k:
            continue
        t = (lg(k + 1) - lg(i + 1) - lg(k - i + 1)
             + lg(N - k + 1) - lg(k - i + 1) - lg(N - 2 * k + i + 1) - logden)
        terms.append(t)
    m = max(terms)
    return math.exp(m) * math.fsum(math.exp(t - m) for t in terms)

def avg_ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    ranks = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for t in range(i, j + 1):
            ranks[order[t]] = r
        i = j + 1
    return ranks

def pearson(a, b):
    n = len(a)
    ma = math.fsum(a) / n; mb = math.fsum(b) / n
    cov = math.fsum((x - ma) * (y - mb) for x, y in zip(a, b))
    va = math.fsum((x - ma) ** 2 for x in a)
    vb = math.fsum((y - mb) ** 2 for y in b)
    if va == 0 or vb == 0:
        return float("nan")
    return cov / math.sqrt(va * vb)

def rho_ind(y, s):
    return pearson(avg_ranks(list(y)), avg_ranks(list(s)))

def r2_ind(y, s):
    my = math.fsum(y) / len(y)
    ss_res = math.fsum((a - b) ** 2 for a, b in zip(y, s))
    ss_tot = math.fsum((a - my) ** 2 for a in y)
    return 1.0 - ss_res / ss_tot

def recall_ind(y, s, ids, guard):
    n = len(y); k = max(3, math.ceil(0.1 * n))
    if guard:
        s9 = [round(float(v), 9) for v in s]
        po = sorted(range(n), key=lambda i: (-s9[i], str(ids[i]), i))[:k]
        lo = sorted(range(n), key=lambda i: (-float(y[i]), str(ids[i]), i))[:k]
    else:
        po = sorted(range(n), key=lambda i: -float(s[i]))[:k]  # stable
        lo = sorted(range(n), key=lambda i: -float(y[i]))[:k]
    return len(set(po) & set(lo)), k

def deg_ind(s):
    c = Counter(round(float(v), 9) for v in s)
    mx = max(c.values()); n = len(s)
    return mx / n >= 0.5, mx / n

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

# ---- re-derive every surface ----
V31 = ["defined_tcell_r1", "defined_tcell_r2", "defined_hepg2_r1", "ogden",
       "cao_pc3", "gse349290", "gse304851_gck", "scenario_gb1", "scenario_gfp",
       "scenario_aav9", "cao_pc3_upgrade", "gba1_esm", "rad51d_esm",
       "gck_missense_esm", "rbm20_splice_esm"]
redec = {}
for s in V31:
    fdir = R + "/paper1_rgs_v3/v3_1/results/frames/" if s in ("gck_missense_esm", "rbm20_splice_esm") \
        else R + "/paper1_rgs_v3/results/frames/"
    z = np.load(fdir + s + ".npz", allow_pickle=True)
    y = [float(v) for v in z["dev_label"]]; ids = list(z["dev_id"])
    g = ga_frozen[s]
    n_nondeg = sum(0 if g["degeneracy_" + a]["degenerate"] else 1 for a in ("primary", "fallback"))
    alpha = 0.05 / n_nondeg
    any_sig = False
    for a in ("primary", "fallback"):
        sc = [float(v) for v in z["dev_" + a]]
        deg, frac = deg_ind(sc)
        ck(f"{s}.{a}.deg", deg == g["degeneracy_" + a]["degenerate"]
           and close(frac, g["degeneracy_" + a]["max_tie_frac9"], 1e-12))
        st = devs[s]["arms"][a]
        if deg:
            ck(f"{s}.{a}.signal_false", st["signal"] is False)
            continue
        h, k = recall_ind(y, sc, ids, False)
        hg, kg = recall_ind(y, sc, ids, True)
        ck(f"{s}.{a}.recall", h == st["hits"] and k == st["k"]
           and close(h / k, st["recall"], 1e-12))
        ck(f"{s}.{a}.recall_guard", hg == st["hits_guard"])
        ck(f"{s}.{a}.recall_anchor", close(h / k, g["frozen_recall_" + a], 1e-12))
        p_int = sf_int(len(y), k, h)
        p_lg = sf_lgamma(len(y), k, h)
        pg_int = sf_int(len(y), kg, hg)
        ck(f"{s}.{a}.p_int", pclose(p_int, st["p_canonical"]), (p_int, st["p_canonical"]))
        ck(f"{s}.{a}.p_lgamma", pclose(p_lg, st["p_canonical"]), (p_lg, st["p_canonical"]))
        ck(f"{s}.{a}.p_guard", pclose(pg_int, st["p_guard"]))
        r2 = r2_ind(y, sc); rho = rho_ind(y, sc)
        ck(f"{s}.{a}.r2", close(r2, st["r2_raw"], 1e-9), (r2, st["r2_raw"]))
        ck(f"{s}.{a}.rho", close(rho, st["rho"], 1e-9), (rho, st["rho"]))
        feasible = math.comb(len(y), k) >= 1.0 / alpha
        sig = bool((feasible and p_int < alpha and pg_int < alpha)
                   or r2 >= FLOOR or rho * rho >= FLOOR)
        ck(f"{s}.{a}.signal", sig == st["signal"])
        any_sig = any_sig or sig
    dec = "deploy" if any_sig else "abstain"
    redec[s] = dec
    ck(f"{s}.decision", dec == devs[s]["decision"])

# HEK v4
sc = pd.read_csv(R + "/paper1_hek_n50_v3/results/all_scores.tsv.gz", sep="\t",
                 float_precision="round_trip")
dev = sc[sc["split"] == "dev"]
y = [float(v) for v in dev["label"]]; ids = list(dev["id"].astype(str))
g4 = json.load(open(R + "/paper1_hek_n50_v4/results/gate_audit.json"))
HEK = ["blind_proxy", "onehot_ridge", "kmer_ridge", "cnn_trainonly", "ensemble_fallback"]
degs = {a: deg_ind([float(v) for v in dev[a]]) for a in HEK}
n_nondeg = sum(0 if degs[a][0] else 1 for a in HEK)
alpha = 0.05 / n_nondeg
ck("hek.alpha", close(alpha, devs["hek_n50_v4"]["arms"]["kmer_ridge"]["alpha_arm"], 1e-12))
any_sig = False; hek025 = {}
for a in HEK:
    st = devs["hek_n50_v4"]["arms"][a]
    if degs[a][0]:
        ck(f"hek.{a}.deg_signal_false", st["signal"] is False)
        hek025[a] = False
        continue
    sv = [float(v) for v in dev[a]]
    h, k = recall_ind(y, sv, ids, False)
    hg, kg = recall_ind(y, sv, ids, True)
    ck(f"hek.{a}.recall_anchor", close(h / k, g4["arms"][a]["dev_tail_recall"], 1e-9))
    p_int = sf_int(len(y), k, h); pg_int = sf_int(len(y), kg, hg)
    ck(f"hek.{a}.p", pclose(p_int, st["p_canonical"]) and pclose(pg_int, st["p_guard"]))
    r2 = r2_ind(y, sv); rho = rho_ind(y, sv)
    ck(f"hek.{a}.fit", close(r2, st["r2_raw"], 1e-9) and close(rho, st["rho"], 1e-9))
    sig = bool((p_int < alpha and pg_int < alpha) or r2 >= FLOOR or rho * rho >= FLOOR)
    ck(f"hek.{a}.signal", sig == st["signal"])
    any_sig = any_sig or sig
    hek025[a] = bool((p_int < 0.025 and pg_int < 0.025) or r2 >= FLOOR or rho * rho >= FLOOR)
redec["hek_n50_v4"] = "deploy" if any_sig else "abstain"
ck("hek.decision", redec["hek_n50_v4"] == devs["hek_n50_v4"]["decision"])
ck("hek.S4", ("deploy" if any(hek025.values()) else "abstain")
   == summ["sensitivities"]["S4_hek_alpha_025"]["decision"])

# eTIS
ze = np.load(R + "/paper1_etis_quasiprospective_v1/results/scores_all.npz", allow_pickle=True)
m = ze["split"] == "dev"
y = [float(v) for v in ze["label"][m]]; ids = list(ze["id"][m])
ge = json.load(open(R + "/paper1_etis_quasiprospective_v1/results/gate_audit.json"))
any_sig = False
for a, nm, col in (("primary", "cnn", "s_cnn_raw"), ("fallback", "ridge", "s_ridge_raw")):
    sv = [float(v) for v in ze[col][m]]
    st = devs["etis_tie"]["arms"][a]
    h, k = recall_ind(y, sv, ids, False)
    hg, kg = recall_ind(y, sv, ids, True)
    ck(f"etis.{a}.recall_anchor", close(h / k, ge["dev_tail_recall"][nm], 1e-12))
    p_int = sf_int(len(y), k, h); pg_int = sf_int(len(y), kg, hg)
    ck(f"etis.{a}.p", pclose(p_int, st["p_canonical"]) and pclose(pg_int, st["p_guard"]))
    r2 = r2_ind(y, sv); rho = rho_ind(y, sv)
    ck(f"etis.{a}.fit", close(r2, st["r2_raw"], 1e-9) and close(rho, st["rho"], 1e-9))
    sig = bool((p_int < 0.025 and pg_int < 0.025) or r2 >= FLOOR or rho * rho >= FLOOR)
    ck(f"etis.{a}.signal", sig == st["signal"])
    any_sig = any_sig or sig
redec["etis_tie"] = "deploy" if any_sig else "abstain"
ck("etis.decision", redec["etis_tie"] == devs["etis_tie"]["decision"])

# ---- test numbers re-read ----
def pv(c):
    return c.get("p", c.get("p_two_sided_sign"))
def sg(c):
    return bool(c["ci95"][1] < 0 and pv(c) < 0.05)
rows = {r["surface"]: r for r in summ["rows"]}
for s in V31:
    sj = json.load(open(R + "/paper1_rgs_v3/v3_1/results/" + s + ".json"))
    c = sj["contrasts"]["rgs_v31_minus_random"]
    r = rows[s]
    ck(f"{s}.test", close(r["test_delta"], c["delta"], 0) and r["test_p"] == pv(c)
       and r["test_significant"] == sg(c)
       and close(r["test_rel_pct"], sj["arms"]["rgs_v31"]["relative_regret_reduction_pct"], 0))
h4 = json.load(open(R + "/paper1_hek_n50_v4/results/summary.json"))
c = h4["primary_cluster_bootstrap"]["contrasts"]["rgs_v3_minus_random"]
ck("hek.test", rows["hek_n50_v4"]["test_p"] == pv(c) and rows["hek_n50_v4"]["test_significant"] == sg(c))
he = json.load(open(R + "/paper1_etis_quasiprospective_v1/results/summary.json"))
c = he["contrasts"]["rgs_minus_random"]
ck("etis.test", rows["etis_tie"]["test_p"] == pv(c) and rows["etis_tie"]["test_significant"] == sg(c))

# ---- sensitivities S2/S3 ----
ca = json.load(open(R + "/paper1_gse349290_v2/results/cnn_audit.json"))
ra = json.load(open(R + "/paper1_gse349290_v2/results/ridge_audit.json"))
s2 = summ["sensitivities"]["S2_gse349290_v2"]
ck("S2.r2", close(s2["cnn_inner_val_r2"], ca["inner_configs"][ca["selected_config"]]["val_r2"], 0)
   and close(s2["ridge_inner_val_r2"], ra["selected_val_r2"], 0))
ck("S2.decision", s2["decision"] == ("deploy" if (s2["cnn_inner_val_r2"] >= FLOOR
                                                  or s2["ridge_inner_val_r2"] >= FLOOR) else "abstain"))
zr = np.load(R + "/paper1_rbm20_splice_v2/results/splice_test_scores.npz", allow_pickle=True)
yr = [float(v) for v in zr["dev_labels"]]; idr = list(zr["dev_ids"])
sv = [float(v) for v in zr["s_esm_dev"]]
h, k = recall_ind(yr, sv, idr, False)
hg, kg = recall_ind(yr, sv, idr, True)
p_int = sf_int(len(yr), k, h); pg_int = sf_int(len(yr), kg, hg)
r2 = r2_ind(yr, sv); rho = rho_ind(yr, sv)
s3 = summ["sensitivities"]["S3_rbm20_splice_v2"]
ck("S3.stats", pclose(p_int, s3["esm_dev"]["p_canonical"])
   and close(r2, s3["esm_dev"]["r2_raw"], 1e-9) and close(rho, s3["esm_dev"]["rho"], 1e-9))
sig3 = bool((p_int < 0.05 and pg_int < 0.05) or r2 >= FLOOR or rho * rho >= FLOOR)
ck("S3.decision", s3["decision"] == ("deploy" if sig3 else "abstain"))
rs = json.load(open(R + "/paper1_rbm20_splice_v2/results/splice_summary.json"))
ck("S3.test", s3["test_p"] == pv(rs["contrasts"]["rgs_minus_random"]))

# ---- counts / goal / predictions ----
cands = proto["surface_set"]["candidates"]
dep = [s for s in cands if redec[s] == "deploy"]
abs_ = [s for s in cands if redec[s] == "abstain"]
ck("counts", summ["n_deployed"] == len(dep) and summ["n_abstained"] == len(abs_)
   and sorted(dep) == sorted(summ["deployed_surfaces"])
   and sorted(abs_) == sorted(summ["abstained_surfaces"]))
allsig = all(rows[s]["test_significant"] for s in dep)
ck("all_deployed_significant", summ["all_deployed_significant"] == allsig)
goal = allsig and redec["gse349290"] == "abstain" and redec["rbm20_splice_esm"] == "abstain"
ck("goal_met", summ["goal_met"] == goal)
costs = sorted(s for s in abs_ if rows[s]["test_significant"])
ck("costs", costs == sorted(c["surface"] for c in summ["abstained_significant_costs"]))
ck("S1", summ["sensitivities"]["S1_legacy_cao_pc3_as_candidate"]["deployed_null_if_counted"]
   == (redec["cao_pc3"] == "deploy" and not rows["cao_pc3"]["test_significant"]))

# ---- deterministic byte-identical re-run ----
tmp = OUT + "/results_rerun_tmp"
os.makedirs(tmp, exist_ok=True)
src = open(REPO + "/checks/v11_methods/run_rgs_v3_2_abstain.py").read()
src2 = src.replace('OUT = R + "/paper1_rgs_v3_2_abstain"', 'OUT = "' + tmp + '"')
assert src2 != src
rp = REPO + "/checks/v11_methods/v3_2_staging_tmp/rerun_v3_2.py"
open(rp, "w").write(src2)
env = dict(os.environ, CUBLAS_WORKSPACE_CONFIG=":4096:8", PYTHONPATH="checks")
pr = subprocess.run(["/root/miniconda3/envs/lucaone_cu128/bin/python", rp],
                    cwd=REPO, env=env, capture_output=True, text=True)
ck("rerun_exit", pr.returncode == 0, pr.stderr[-500:])
for f in ("summary.json", "gate_audit.json", "dev_stats.json"):
    a = open(OUT + "/results/" + f, "rb").read()
    b = open(tmp + "/results/" + f, "rb").read()
    ck("byte_identical:" + f, a == b)

npass = sum(1 for c in checks if c["pass"])
res = {"round": 2, "n_checks": len(checks), "n_pass": npass,
       "n_fail": len(checks) - npass, "pass": npass == len(checks), "checks": checks}
json.dump(res, open(OUT + "/results/round2_results.json", "w"), indent=1)
print("ROUND2: %d checks, %d pass, %d fail" % (len(checks), npass, len(checks) - npass), flush=True)
sys.exit(0 if res["pass"] else 1)