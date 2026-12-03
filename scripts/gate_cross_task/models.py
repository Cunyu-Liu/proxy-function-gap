"""Fit the prespecified fluorescence scorers and the two engineering portfolios on CUDA."""
import argparse
from itertools import combinations
import json
import os
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

TEAMS = Path("/teams/HoulabData_1788502323/liucunyu/proxy_function_gap")
OUT = Path(os.getenv("GATE_CROSS_TASK_OUTPUT", TEAMS / "paper1_gate_cross_task_v1"))
GFP = TEAMS / "scenario_gfp_v1"
SEED = 20261204


def gpu(x):
    return torch.as_tensor(x, device="cuda", dtype=torch.float64)


def solve(kernel, y, penalty):
    matrix = kernel.clone()
    matrix.diagonal().add_(penalty)
    weights = torch.cholesky_solve(y[:, None], torch.linalg.cholesky(matrix))[:, 0]
    assert (matrix @ weights - y).norm() / y.norm() < 1e-8
    return weights


def engineering(name):
    code = {"concrete": 165, "airfoil": 291}[name]
    raw = pd.read_csv(OUT / "raw" / f"r11_uci_{code}.csv")
    features, label = list(raw.columns[:-1]), raw.columns[-1]
    assert raw.notna().all().all()
    frame = raw.groupby(features, as_index=False, sort=True)[label].mean()
    frame["id"] = np.arange(len(frame)).astype(str)
    groups = features[:-1] if name == "concrete" else features[1:]
    frame["group"] = frame.groupby(groups, sort=True).ngroup()
    frame["axis"] = frame.Water / frame.Cement if name == "concrete" else frame["free-stream-velocity"]
    table = frame.groupby("group").agg(size=("id", "size"), shift_value=("axis", "first"))
    rng = np.random.default_rng(SEED)
    table["tie"] = rng.permutation(len(table))
    table = table.sort_values(["shift_value", "tie"], ascending=[False, True])
    def take(ordered, fraction):
        before = ordered["size"].cumsum().shift(fill_value=0)
        return ordered.index[before < fraction * len(frame)]
    target = take(table, .35)
    rest = table.drop(target)
    dev = take(rest.iloc[rng.permutation(len(rest))], .25)
    frame["split"] = np.select([frame.group.isin(target), frame.group.isin(dev)], ["test", "dev"], default="train")
    assert frame.groupby("group").split.nunique().max() == 1
    x = gpu(frame[features].to_numpy())
    mask = torch.tensor(frame.split.eq("train").to_numpy(), device="cuda")
    x = (x - x[mask].mean(0)) / x[mask].std(0, unbiased=False).clamp_min(1e-12)
    labels = frame[label].to_numpy() * (-1 if name == "airfoil" else 1)
    y = gpu(labels)[mask]
    center = y.mean()
    dist = torch.cdist(x, x[mask]).square()
    training_dist = dist[mask]
    bandwidth = training_dist[training_dist > 1e-10].median()
    for key, kernel in [("primary", torch.exp(-dist / bandwidth)), ("fallback", x @ x[mask].T)]:
        weights = solve(kernel[mask], y - center, .1)
        frame[key] = (kernel @ weights + center).cpu().numpy()
    frame["label"] = labels
    frame[["id", "group", "split", "label", "primary", "fallback"]].to_csv(OUT / "models" / f"{name}.csv.gz", index=False)
    return dict(raw_rows=len(raw), used_rows=len(frame), unique_groups=len(table), sign=-1 if name=="airfoil" else 1,
                split_rows=frame.split.value_counts().to_dict(), split_groups=frame.groupby("split").group.nunique().to_dict(),
                shift_axis=frame.groupby("split")["axis"].agg(["min","max"]).to_dict("index"), bandwidth_squared=bandwidth.item())


def gfp_inputs():
    low = pd.read_csv(GFP / "learner/low_order_labeled.csv")
    train = low[low.role.eq("train")].sort_values("variant_id").reset_index(drop=True)
    dev = low[low.role.eq("dev")].copy()
    high = pd.read_csv(GFP / "learner/high_order_sequences.csv")
    ids = pd.concat([dev.variant_id, high.variant_id], ignore_index=True)
    vocab = sorted({token for name in train.variant_id for token in name.split(":")})
    lookup = {v: i for i, v in enumerate(vocab)}
    def encode(names):
        mat = np.zeros((len(names), len(vocab)), np.float32)
        for i, name in enumerate(names):
            for token in name.split(":"):
                if token in lookup:
                    mat[i, lookup[token]] = 1
        return mat
    order = np.random.default_rng(SEED).permutation(len(train))
    cut = 4 * len(train) // 5
    assert len(train)==7046 and len(dev)==1410 and len(high)==16000 and ids.is_unique
    return train, ids, encode(train.variant_id), encode(ids), order[:cut], order[cut:]


def interaction_fit(name, x, tx, y, fit, val):
    # Each observed double substitution has its own unique pair indicator.
    # Eliminating that coefficient gives the exact original ridge objective.
    features = [tuple(np.flatnonzero(row)) for row in x]
    assert all(len(row) in (1,2) for row in features) and len(set(features)) == len(x)
    def design(block):
        value = gpu(block)
        return torch.cat([torch.ones(len(block),1,device="cuda",dtype=value.dtype), value],dim=1)

    def fit_model(rows, penalty):
        size = x.shape[1]+1
        gram = torch.zeros(size,size,device="cuda",dtype=torch.float64)
        rhs = torch.zeros(size,device="cuda",dtype=torch.float64)
        for part in np.array_split(rows, (len(rows)+255)//256):
            a=design(x[part])
            weights=gpu([penalty/(1+penalty) if name=="interaction" and len(features[i])==2 else 1 for i in part])
            gram += a.T @ (weights[:,None]*a)
            rhs += a.T @ (weights*gpu(y[part]))
        gram.diagonal().add_(penalty)
        coef=torch.cholesky_solve(rhs[:,None],torch.linalg.cholesky(gram))[:,0]
        assert (gram @ coef-rhs).norm()/rhs.norm()<1e-8
        pairs=[int(i) for i in rows if len(features[i])==2] if name=="interaction" else []
        lookup={features[i]:j for j,i in enumerate(pairs)}
        adjustments=[]
        for j in range(0,len(pairs),256):
            part=pairs[j:j+256]
            adjustments.append((gpu(y[part])-design(x[part])@coef)/(1+penalty))
        delta=torch.cat(adjustments) if adjustments else coef[:0]
        return coef,lookup,delta

    def score(block, model):
        coef,lookup,delta=model
        pieces=[]
        for start in range(0,len(block),256):
            data=block[start:start+256]
            prediction=design(data)@coef
            if lookup:
                matches=[(i,lookup[p]) for i,row in enumerate(data) for p in combinations(np.flatnonzero(row),2) if p in lookup]
                if matches:
                    i,j=zip(*matches)
                    prediction.index_add_(0,torch.tensor(i,device="cuda"),delta[list(j)])
            pieces.append(prediction)
        return torch.cat(pieces)

    path=[]
    for penalty in (.1,1.,10.):
        model=fit_model(fit,penalty)
        mse=((score(x[val],model)-gpu(y[val]))**2).mean().item()
        path.append((mse,penalty))
    _,penalty=min(path)
    model=fit_model(np.arange(len(x)),penalty)
    torch.save({"weights":model[0].cpu(),"pairs":{tuple(map(int,k)):v for k,v in model[1].items()},"delta":model[2].cpu(),"penalty":penalty}, OUT/"models"/f"{name}.pt")
    return score(tx,model).cpu().numpy(),dict(penalty=penalty,validation_mse=path,n_pair_terms=len(model[1]))


def boosting(x, tx, y, fit, val):
    import cupy as cp
    import xgboost as xgb
    assert xgb.build_info()["USE_CUDA"]
    x, y = cp.asarray(x), cp.asarray(y)
    train = xgb.DMatrix(x[fit],label=y[fit])
    valid = xgb.DMatrix(x[val],label=y[val])
    records=[]
    for depth in (2,4,6):
        params = dict(device="cuda", tree_method="hist", objective="reg:squarederror", eta=.05, max_depth=depth, seed=SEED, nthread=3)
        booster = xgb.Booster(params, [train,valid])
        best, best_round, iteration = float("inf"), 0, 0
        trace=[]
        while iteration - best_round < 50:
            booster.update(train, iteration)
            iteration += 1
            loss = float(booster.eval(valid, name="validation").split(":")[-1])
            trace.append(loss)
            if loss < best:
                best,best_round = loss,iteration
        records.append(dict(depth=depth,best_round=best_round,stop_round=iteration,rmse=best))
        np.save(OUT/"models"/f"xgb_depth{depth}_validation_rmse.npy",trace)
    choice=min(records,key=lambda row:(row["rmse"],row["depth"]))
    params["max_depth"]=choice["depth"]
    full=xgb.train(params,xgb.DMatrix(x,label=y),num_boost_round=choice["best_round"])
    assert json.loads(full.save_config())["learner"]["generic_param"]["device"].startswith("cuda")
    pred=full.inplace_predict(cp.asarray(tx))
    assert isinstance(pred,cp.ndarray)
    full.save_model(OUT/"models"/"boost.ubj")
    return cp.asnumpy(pred),dict(selected=choice,validation=records,xgboost=xgb.__version__)


def main(name):
    assert torch.cuda.is_available()
    (OUT/"models").mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    if name in ("concrete","airfoil"):
        meta=engineering(name)
    else:
        train, ids, x, tx, fit, val=gfp_inputs()
        y=train.DMS_score.to_numpy()
        scores, meta=boosting(x,tx,y,fit,val) if name=="boost" else interaction_fit(name,x,tx,y,fit,val)
        assert np.isfinite(scores).all()
        np.savez_compressed(OUT/"models"/f"{name}_scores.npz",id=ids.to_numpy(dtype=str),score=scores)
        meta.update(n_train=len(x),vocabulary=x.shape[1],n_inner_fit=len(fit),n_inner_val=len(val))
    meta.update(model=name,seconds=time.monotonic()-start,torch=torch.__version__,cuda=torch.version.cuda,device=torch.cuda.get_device_name())
    (OUT/"models"/f"{name}.json").write_text(json.dumps(meta,indent=2)+"\n")
    print(json.dumps(meta),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name",choices=["concrete","airfoil","additive","interaction","boost"])
    main(parser.parse_args().name)
