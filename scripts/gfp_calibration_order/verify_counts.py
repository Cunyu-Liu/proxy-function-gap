"""Independent rank reconstruction and a post-hoc, equal-alpha policy comparison."""
import json
import math

import numpy as np
import pandas as pd

from evaluate import CACHE, GFP, OUT
from orthologs import BASE, ROOT, STEMS


def rank(frame, field):
    values = frame[field].to_numpy(dtype=float)
    if field != "label":
        values = values.round(9)
    ordered = pd.DataFrame({"value":values, "id":frame.variant_id.to_numpy()}).sort_values(
        ["value","id"],ascending=[False,True],kind="stable")
    return np.argsort(ordered.index.to_numpy())+1


def verify_panels(data, test, file_cal, file_test, source):
    records = json.loads(file_cal.read_text())
    panels = records if source else records["panels"]
    results = json.loads(file_test.read_text())
    arms = ["cnn","ridge"]
    ranked = {a:rank(test,a) for a in arms}
    elite = rank(test,"label") <= math.ceil(len(test)/10)
    for name,c in panels.items():
        frame = data[0 if name=="original_dev" else int(name[5])].sort_values("variant_id").reset_index(drop=True)
        if name.endswith("_matched"):
            sample = np.random.default_rng(20261203).choice(len(frame),c["n"],replace=False)
            frame = frame.iloc[sample]
        active = rank(frame,"label") <= math.ceil(len(frame)/10)
        for arm in arms:
            t = sorted(rank(frame,arm)[active])[math.ceil((active.sum()+1)*.95)-1]
            assert t == c["t"][arm], (name,arm,t,c["t"][arm])
            result = results["panels"][name]["arms"][arm]
            prefix = math.ceil(len(test)*int(t)/len(frame))
            assert prefix == result["prefix"] and (elite & (ranked[arm] <= prefix)).sum()==result["hits"]
            assert (elite & (ranked[arm]*len(frame)<=len(test)*int(t))).sum()==result["strict_hits"]


def verify_source():
    with np.load(CACHE) as z:
        def get_frame(part):
            mask=z["split"]==part
            return pd.DataFrame(dict(variant_id=z["id"][mask],label=z["label"][mask],cnn=z["proxy"][mask],ridge=z["ridge"][mask]))
        dev,test=get_frame("dev"),get_frame("test")
    raw=pd.read_csv(GFP/"raw/GFP_AEQVI_Sarkisyan_2016.csv",usecols=["mutant","DMS_score"]).rename(columns={"mutant":"variant_id","DMS_score":"label"})
    mid=pd.read_csv(GFP/"evaluator/pressure_excluded_manifest.csv").merge(raw,on="variant_id",validate="one_to_one")
    for a in ("cnn","ridge"):
        with np.load(OUT/f"{a}.npz") as z:
            mid=mid.merge(pd.DataFrame({"variant_id":z["variant_id"],a:z["score"]}),on="variant_id",validate="one_to_one")
    verify_panels({0:dev,3:mid[mid.order==3],4:mid[mid.order==4]},test,OUT/"calibration.json",OUT/"results.json",True)


def verify_external(gene):
    dest=ROOT/gene
    source=pd.read_csv(ROOT/BASE,keep_default_na=False)
    labels=source[source.gene==STEMS[gene]].groupby("aa_genotype_native").replicates_mean_brightness.mean()
    frame=pd.read_csv(dest/"scores.csv.gz",float_precision="round_trip")
    frame["label"]=frame.variant_id.map(labels)
    assert frame.label.notna().all()
    test=frame.loc[frame.order>=5].copy()
    verify_panels({k:frame[frame.order==k] for k in (2,3,4)},test,dest/"calibration.json",dest/"results.json",False)
    if gene=="amacGFP":
        # Identify which of the two 42-substitution rows is exactly present in source training.
        from orthologs import reference
        train_seqs=set(pd.read_csv(GFP/"learner/low_order_labeled.csv").query("role=='train'").mutated_sequence)
        omit=[]
        for name in test.loc[test.order==42,"variant_id"]:
            seq=list(reference(gene))
            for token in name.split(":"):
                seq[int(token[1:-1])]=token[-1]
            if "".join(seq) in train_seqs:
                omit.append(name)
        assert len(omit)==1
        test=test.loc[~test.variant_id.isin(omit)]
    test=test.sort_values("variant_id").reset_index(drop=True)
    n=len(test)
    # A panel's relative order equals the restriction of the pool's total order.
    ranks={field:rank(test,field) for field in ("cnn","ridge","label")}
    runs=pd.read_csv(dest/"pilot_draws.csv").set_index(["seed","policy"])
    sensitivity=[]
    for seed in range(200):
        perm=np.random.default_rng(seed).permutation(n)
        pilot, remaining=perm[:400],perm[400:]
        pe=pilot[np.argsort(ranks["label"][pilot])[:40]]
        nt=len(remaining)
        elite=remaining[np.argsort(ranks["label"][remaining])[:math.ceil(nt/10)]]
        cuts={}
        for arm in ("cnn","ridge"):
            vals=ranks[arm]
            pool=np.sort(vals[pilot])
            elite_ranks=np.sort(np.searchsorted(pool,vals[pe])+1)
            cuts[arm]=(int(elite_ranks[36]),int(elite_ranks[38]))
        pick=min(cuts,key=lambda arm:cuts[arm][1])
        for method,arm,t in [("gate",pick,cuts[pick][1]),("single_cnn","cnn",cuts["cnn"][0]),
                             ("single_ridge","ridge",cuts["ridge"][0]),("fixed05_ridge","ridge",cuts["ridge"][1]),
                             ("fixed05_cnn","cnn",cuts["cnn"][1])]:
            m=math.ceil(nt*t/400)
            vals=ranks[arm]
            threshold=np.partition(vals[remaining],m-1)[m-1]
            hits=int(np.sum(vals[elite]<=threshold))
            if method in ("gate","single_cnn","single_ridge"):
                row=runs.loc[(seed,method)]
                assert (m,hits,arm)==(row.prefix,row.hits,row.arm)
            if method.startswith("fixed05"):
                sensitivity.append(dict(seed=seed,policy=method,prefix=m,hits=hits,elite=len(elite),coverage=hits/len(elite),cost=(400+m)/n))
    df=pd.DataFrame(sensitivity)
    df.to_csv(dest/"matched_alpha_draws.csv",index=False)
    info={}
    for method,rows in df.groupby("policy"):
        gate=runs.xs("gate",level="policy").sort_index()
        rows=rows.sort_values("seed")
        info[method]=dict(coverage_count=int((rows.coverage>=.9).sum()), median_coverage=float(rows.coverage.median()),
                          median_cost=float(rows.cost.median()),identical_prefix_and_hits=int(((rows.prefix.to_numpy()==gate.prefix.to_numpy())&(rows.hits.to_numpy()==gate.hits.to_numpy())).sum()),
                          median_gate_minus_fixed_cost=float(np.median(gate.cost.to_numpy()-rows.cost.to_numpy())))
    (dest/"matched_alpha.json").write_text(json.dumps(info,indent=2)+"\n")
    print(gene,info,flush=True)


if __name__=="__main__":
    verify_source()
    for gene in STEMS:
        verify_external(gene)
    print("Read-only reconstruction matched all primary panels and 1,800 previously computed pilot policy rows.")
