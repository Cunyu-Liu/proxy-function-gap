"""Check the finite-inventory estimand and the CUDA kernel against independent identities."""
import argparse
from itertools import combinations
from math import comb
import json

import numpy as np
import pandas as pd
import torch

from models import OUT, gfp_inputs, gpu
from policy import utility
from run import NAMES, SCALE, RESULTS, inputs


def independent_value(y,s,b=16):
    # Count all subsets whose maximum belongs to each tied score group.
    tab=pd.DataFrame({"y":y,"s":np.round(s,9)}).groupby("s").y.agg(["size","mean"]).sort_index()
    n=len(y)
    end=np.cumsum(tab["size"].to_numpy())
    previous=0
    value=0.
    for c,mean in zip(end,tab["mean"]):
        count=comb(int(c),b) if c>=b else 0
        value+=((count-previous)/comb(n,b))*mean
        previous=count
    return value


def math_check():
    rng=np.random.default_rng(77)
    y=rng.normal(size=20);s=rng.integers(0,4,size=20)
    vals=[]
    for candidates in combinations(range(20),16):
        idx=np.array(candidates); winners=idx[s[idx]==s[idx].max()];vals.append(y[winners].mean())
    np.testing.assert_allclose([utility(y,s),independent_value(y,s)],np.mean(vals),atol=1e-13)
    for name in (*NAMES,*SCALE):
        if not (RESULTS/f"{name}_draws.csv.gz").exists():
            continue
        dev,target=inputs(name)
        rng=np.random.default_rng(29)
        rng.choice(len(dev),200,replace=False)
        idx=rng.choice(len(target),200,replace=False)
        pool=target.drop(idx)
        records=pd.read_csv(RESULTS/f"{name}_draws.csv.gz")
        pair=records[records.seed==29].iloc[0]
        assert len(pool)==pair.remaining and set(target.iloc[idx].id).isdisjoint(pool.id)
        for arm in ("primary","fallback"):
            v=independent_value(pool.label.to_numpy(),pool[arm].to_numpy())
            assert abs(v-pair[arm+"_utility"])<1e-9
        assert ((records.oracle_tie|(records.oracle_primary==records.chose_primary))==records.correct).all()
    print("Exact enumeration of 4,845 subsets and independent integer-combination check on saved task outcomes passed.")


def kernel_check():
    train,ids,x,tx,_,_=gfp_inputs()
    pick=np.array([0,45,300,1410,4500,7400,12000,16000])
    report={}
    for name in ("additive","interaction"):
        fit=torch.load(OUT/"models"/f"{name}.pt",map_location="cuda",weights_only=True)
        coef=fit["weights"];penalty=fit["penalty"]
        K=gpu(tx[pick]) @ gpu(x).T
        K=1+K if name=="additive" else 1+K+K*(K-1)/2
        predictions=[]
        for start in range(0,len(x),256):
            piece=x[start:start+256]
            pred=coef[0]+gpu(piece)@coef[1:]
            if name=="interaction":
                for i,row in enumerate(piece):
                    key=tuple(map(int,np.flatnonzero(row)))
                    if key in fit["pairs"]:
                        pred[i]+=fit["delta"][fit["pairs"][key]]
            predictions.append(pred)
        dual=(gpu(train.DMS_score.to_numpy())-torch.cat(predictions))/penalty
        direct=(K@dual).cpu().numpy()
        with np.load(OUT/"models"/f"{name}_scores.npz") as z:
            assert np.array_equal(ids.to_numpy(dtype=str)[pick],z["id"][pick])
            difference=float(np.abs(direct-z["score"][pick]).max())
        assert difference<1e-6,(name,difference)
        report[name]=difference
    (RESULTS/"kernel_verification.json").write_text(json.dumps(report,indent=2)+"\n")
    print(report)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",choices=["math","kernel"])
    math_check() if parser.parse_args().stage=="math" else kernel_check()
