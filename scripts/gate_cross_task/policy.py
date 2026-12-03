"""Finite-pool BoN utility, fractional tails, and the controlled gate ablation."""
from functools import lru_cache
import math
import numpy as np


@lru_cache(maxsize=256)
def best_rank_weights(n, budget=16):
    """Probability that rank i wins an unordered sample of budget items without replacement."""
    if n < budget:
        raise ValueError("Fewer candidates than the decision budget")
    ranks=np.arange(1,n-budget+1)
    weights=np.zeros(n)
    weights[0]=budget/n
    weights[1:n-budget+1]=weights[0]*np.cumprod((n-budget+1-ranks)/(n-ranks))
    assert abs(weights.sum()-1)<1e-12
    return weights


def utility(y, scores, budget=16):
    scores=np.round(scores,9)
    order=np.argsort(-scores,kind="stable")
    sorted_scores=scores[order]
    first=np.r_[0, np.flatnonzero(sorted_scores[1:]!=sorted_scores[:-1])+1]
    widths=np.diff(np.r_[first,len(y)])
    group_y=np.add.reduceat(y[order],first)/widths
    mass=np.add.reduceat(best_rank_weights(len(y),budget),first)
    return float(mass @ group_y)


def top_membership(values, k):
    cutoff=np.partition(values,len(values)-k)[len(values)-k]
    above=values>cutoff
    tied=values==cutoff
    return above.astype(float) + tied*((k-above.sum())/tied.sum())


def decide(panel):
    y=panel["label"].to_numpy()
    ids=panel["id"].to_numpy(dtype=str)
    k=(len(y)+9)//10
    weighted_truth=top_membership(y,k)
    exact_elites=np.lexsort((ids,-y))[:k]
    q=math.ceil(19*(k+1)/20)
    values,recalls,cutoffs,degenerate=[],[],[],[]
    for arm in ("primary","fallback"):
        scores=panel[arm].to_numpy().round(9)
        degenerate.append(np.unique(scores,return_counts=True)[1].max()>=len(y)/2)
        values.append(utility(y,scores))
        recalls.append(float(top_membership(scores,k) @ weighted_truth/k))
        order=np.lexsort((ids,-scores))
        rank=np.empty(len(y),dtype=int)
        rank[order]=np.arange(1,len(y)+1)
        cutoffs.append(int(np.sort(rank[exact_elites])[q-1]) if q<=k else len(y))
    better=values[0]>values[1]+1e-10
    dual=bool(better and recalls[0]>recalls[1]+1e-12)
    guarded=bool(not degenerate[0] and (degenerate[1] or dual))
    return {"dual":dual,"guarded_dual":guarded,"utility":bool(better),
            "ctc":bool(cutoffs[0]<=cutoffs[1])}
