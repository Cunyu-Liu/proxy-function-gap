"""Run nine fixed inventories and compare the prespecified scorers and gate components."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from models import GFP, OUT, TEAMS
from policy import decide, utility

GFP_NAMES=("avGFP","amacGFP","cgreGFP","ppluGFP2")
NAMES=(*GFP_NAMES,"GCK","GBA1","RAD51D","concrete","airfoil")
SCALE={"scale_GCK":"gck_missense","scale_GBA1":"gba1","scale_RAD51D":"rad51d"}
CACHE=TEAMS/"paper1_rgs_multisurface_v2/results/cache/scenario_gfp.npz"
RESULTS=OUT/"results"


def inputs(name):
    if name in SCALE:
        with np.load(TEAMS/f"paper1_esm_scale_ablation_v1/results/scores_{SCALE[name]}.npz",allow_pickle=True) as z:
            f=pd.DataFrame(dict(id=z["ids"],label=z["y"],primary=z["s9_esm35"],fallback=z["s9_esm8"],
                split=np.select([z["dev_mask"],z["test_mask"]],["dev","test"],default="train")))
    elif name=="avGFP":
        with np.load(CACHE) as z:
            f=pd.DataFrame({k:z[v] for k,v in dict(id="id",label="label",primary="proxy",fallback="ridge",split="split").items()})
    elif name in GFP_NAMES:
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"gfp_calibration_order"))
        from orthologs import read_rows, ROOT
        labels,_=read_rows(name)
        scores=pd.read_csv(ROOT/name/"scores.csv.gz",float_precision="round_trip")
        f=scores.merge(labels[["variant_id","label","source_overlap"]],on="variant_id",validate="one_to_one")
        f=f.loc[~f.source_overlap].rename(columns={"cnn":"primary","ridge":"fallback","variant_id":"id"})
        f["split"]=np.select([f.order==2,f.order>=5],["dev","test"],default="unused")
    elif name=="GCK":
        folder=TEAMS/"paper1_gse304851_missense_v1/results"
        f=pd.concat([pd.read_csv(folder/f"{s}_frame_A_primary.tsv.gz",sep="\t").assign(split=s) for s in ("dev","test")])
        f=f.rename(columns={"s_esm_r9":"primary","s_onehot_r9":"fallback"})
    elif name in ("GBA1","RAD51D"):
        with np.load(TEAMS/f"paper1_{name.lower()}_esm_v1/results/test_scores.npz",allow_pickle=True) as z:
            f=pd.concat([pd.DataFrame(dict(id=z[s+"_ids"],label=z[s+"_labels"],primary=z["s_esm"+t],
                                          fallback=z["s_onehot"+t],split=s)) for s,t in (("dev","_dev"),("test",""))])
    else:
        f=pd.read_csv(OUT/"models"/f"{name}.csv.gz",float_precision="round_trip",dtype={"id":str})
    f=f.loc[f.split.isin(["dev","test"]),["id","split","label","primary","fallback"]].copy()
    f.id=f.id.astype(str)
    assert f.id.is_unique and np.isfinite(f[["label","primary","fallback"]]).all().all()
    return [f.loc[f.split==s].sort_values("id").reset_index(drop=True) for s in ("dev","test")]


def gate(name):
    dev,target=inputs(name)
    rows=[]
    info={"task":name,"n_dev":len(dev),"n_test":len(target)}
    if len(dev)<200 or len(target)<=216:
        info["status"]="below prespecified sample threshold"
    else:
        info["status"]="evaluated"
        for arm in ("primary","fallback"):
            info[arm+"_dev_max_tie"]=float(dev[arm].round(9).value_counts(normalize=True).max())
            info[arm+"_test_max_tie"]=float(target[arm].round(9).value_counts(normalize=True).max())
        for seed in range(200):
            rng=np.random.default_rng(seed)
            source=dev.iloc[rng.choice(len(dev),200,replace=False)]
            pilot_ids=rng.choice(len(target),200,replace=False)
            target_pilot=target.iloc[pilot_ids]
            rest=target.drop(pilot_ids)
            y=rest.label.to_numpy()
            sd=y.std()
            assert sd>0
            p,f=[utility(y,rest[a].to_numpy()) for a in ("primary","fallback")]
            choices={"always_primary":True,"always_fallback":False}
            for source_name,cal in (("source",source),("target",target_pilot)):
                choices.update({source_name+"_"+key:v for key,v in decide(cal).items()})
            for policy,primary in choices.items():
                loss=max(p,f)-(p if primary else f)
                rows.append(dict(task=name,family="GFP" if name in GFP_NAMES else name,seed=seed,policy=policy,
                    chose_primary=primary,oracle_primary=p>f+1e-10,oracle_tie=abs(p-f)<=1e-10,correct=loss<=1e-10,
                    oracle_loss_sd=loss/sd,primary_utility=p,fallback_utility=f,remaining=len(rest),gap_sd=abs(p-f)/sd,target_labels=200 if policy.startswith("target") else 0))
        pd.DataFrame(rows).to_csv(RESULTS/f"{name}_draws.csv.gz",index=False)
    (RESULTS/f"{name}_inventory.json").write_text(json.dumps(info,indent=2)+"\n")
    print(info,flush=True)


def summarize():
    panels=[json.loads((RESULTS/f"{n}_inventory.json").read_text()) for n in NAMES]
    frames=[pd.read_csv(RESULTS/f"{t['task']}_draws.csv.gz") for t in panels if t["status"]=="evaluated"]
    df=pd.concat(frames)
    df["wrong_primary"]=df.chose_primary & ~df.correct
    df["wrong_fallback"]=~df.chose_primary & ~df.correct
    stats=df.groupby(["family","task","policy"]).agg(accuracy=("correct","mean"),loss_sd=("oracle_loss_sd","mean"),
        pick_primary=("chose_primary","mean"),primary_wins=("oracle_primary","mean"),oracle_ties=("oracle_tie","sum"),
        wrong_primary=("wrong_primary","sum"),wrong_fallback=("wrong_fallback","sum"),replays=("seed","size")).reset_index()
    stats.to_csv(RESULTS/"per_task.csv",index=False)
    metrics=["accuracy","loss_sd","pick_primary"]
    families=stats.groupby(["family","policy"])[metrics].mean().reset_index()
    families.to_csv(RESULTS/"per_family.csv",index=False)
    macro=families.groupby("policy")[metrics].mean()
    macro.to_csv(RESULTS/"macro.csv")
    def compare(new,old):
        gain=macro.loc[new,"accuracy"]-macro.loc[old,"accuracy"]
        saving=macro.loc[old,"loss_sd"]-macro.loc[new,"loss_sd"]
        return dict(accuracy_gain=float(gain),loss_saved_sd=float(saving),passed=bool(gain>=.05 and saving>=.01))
    engineering=stats[stats.task.isin(["concrete","airfoil"])].pivot(index="task",columns="policy",values="loss_sd")
    extra=(engineering.target_utility-engineering.source_dual).to_dict()
    cheaper=all(macro.loc["target_utility","loss_sd"]<macro.loc[k,"loss_sd"] for k in ("always_primary","always_fallback","target_ctc"))
    part_a=compare("target_utility","source_utility")
    part_b=compare("target_utility","target_dual")
    report=dict(inventories=panels,macro=macro.to_dict("index"),source_effect=part_a,head_effect=part_b,
        beats_fixed_and_ctc=bool(cheaper),engineering_extra_loss_sd=extra,
        beats_guarded=bool(macro.loc["target_utility","loss_sd"]<min(macro.loc["source_guarded_dual","loss_sd"],macro.loc["target_guarded_dual","loss_sd"])),
        upgrade=bool(part_a["passed"] and part_b["passed"] and cheaper and len(extra)==2 and max(extra.values())<=.02))
    report["upgrade"]=report["upgrade"] and report["beats_guarded"]
    (RESULTS/"gate_summary.json").write_text(json.dumps(report,indent=2)+"\n")
    print(macro.to_string(),part_a,part_b,extra,flush=True)


def scale_summary():
    rows=pd.concat([pd.read_csv(RESULTS/f"{n}_draws.csv.gz") for n in SCALE],ignore_index=True)
    bytask=rows.groupby(["task","policy"]).agg(accuracy=("correct","mean"),loss_sd=("oracle_loss_sd","mean"),
        oracle_35m=("oracle_primary","mean"),mean_gap_sd=("gap_sd","mean"),select_35m=("chose_primary","mean"),
        ties=("oracle_tie","sum")).reset_index()
    bytask.to_csv(RESULTS/"scale_tasks.csv",index=False)
    m=bytask.groupby("policy")[["accuracy","loss_sd","select_35m"]].mean()
    m.to_csv(RESULTS/"scale_macro.csv")
    def compare(old):
        acc=float(m.loc["target_utility","accuracy"]-m.loc[old,"accuracy"])
        loss=float(m.loc[old,"loss_sd"]-m.loc["target_utility","loss_sd"])
        return {"accuracy_gain":acc,"loss_saved_sd":loss,"pass":acc>=.05 and loss>=.01}
    r={"source":compare("source_utility"),"head":compare("target_guarded_dual"),
       "beats_fixed":bool(m.loc["target_utility","loss_sd"]<min(m.loc["always_primary","loss_sd"],m.loc["always_fallback","loss_sd"])),
       "macro":m.to_dict("index")}
    (RESULTS/"scale_summary.json").write_text(json.dumps(r,indent=2)+"\n")
    print(m.to_string(),r["source"],r["head"],r["beats_fixed"],flush=True)

def evaluate_models():
    with np.load(CACHE) as z:
        frame=pd.DataFrame({k:z[v] for k,v in dict(id="id",label="label",cnn="proxy",ridge="ridge",split="split").items()})
    frame=frame.loc[frame.split.isin(["dev","test"])]
    for name in ("additive","interaction","boost"):
        with np.load(OUT/"models"/f"{name}_scores.npz") as z:
            temp=pd.DataFrame(dict(id=z["id"],score=z["score"])).rename(columns={"score":name})
        frame=frame.merge(temp,on="id",validate="one_to_one")
    pools=pd.read_csv(GFP/"learner/high_order_sequences.csv",usecols=["variant_id","pool_id"]).rename(columns={"variant_id":"id"})
    rows=[]
    def record(f,split):
        y=f.label.to_numpy()
        for model in ("cnn","ridge","additive","interaction","boost"):
            s=f[model].to_numpy()
            rows.append(dict(split=split,model=model,n=len(f),utility=utility(y,s),
                             mse=float(np.mean((y-s)**2)),spearman=float(spearmanr(y,s).statistic),sd=float(y.std())))
    for s in ("dev","test"):
        part=frame.loc[frame.split==s]
        assert len(part)==(1410 if s=="dev" else 16000)
        record(part,s)
        if s=="test":
            for pid,g in part.merge(pools,on="id",validate="one_to_one").groupby("pool_id"):
                record(g,pid)
    stats=pd.DataFrame(rows)
    stats.to_csv(RESULTS/"architecture.csv",index=False)
    test=stats.loc[stats.split=="test"].set_index("model")
    strongest=test.loc[["cnn","ridge"],"utility"].idxmax()
    piv=stats[stats.split.str.startswith("pool")].pivot(index="split",columns="model",values="utility")
    assert len(piv)==16
    def compare(a,b):
        effect=float((test.loc[a,"utility"]-test.loc[b,"utility"])/test.loc[a,"sd"])
        wins=int((piv[a]>piv[b]).sum())
        return dict(reference=b,delta_sd=effect,pool_wins=wins,passes=bool(effect>=.02 and wins>=12))
    result={name:compare(name,strongest) for name in ("additive","interaction","boost")}
    result["interaction_vs_additive"]=compare("interaction","additive")
    (RESULTS/"architecture_summary.json").write_text(json.dumps(result,indent=2)+"\n")
    print(test.to_string(),result,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["panels","summary","architecture","scale"])
    parser.add_argument("tasks",nargs="*")
    args=parser.parse_args()
    RESULTS.mkdir(parents=True,exist_ok=True)
    if args.stage=="panels":
        for task in args.tasks or NAMES:
            assert task in NAMES or task in SCALE
            gate(task)
    elif args.stage=="scale":
        scale_summary()
    elif args.stage=="summary":
        summarize()
    else:
        evaluate_models()
