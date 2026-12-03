"""Explain constant dev predictions using mutation-token support, without outcome labels."""
import json
from itertools import combinations

import numpy as np
import pandas as pd
from models import GFP, OUT


def main():
    low=pd.read_csv(GFP/"learner/low_order_labeled.csv",usecols=["role","variant_id"])
    train=[tuple(sorted(name.split(":"))) for name in low.loc[low.role=="train","variant_id"]]
    vocabulary={s for row in train for s in row}
    pairs={p for row in train for p in combinations(row,2)}
    high=pd.read_csv(GFP/"learner/high_order_sequences.csv",usecols=["variant_id"])
    report={"n_training_tokens":len(vocabulary),"n_training_pairs":len(pairs)}
    for split,ids in (("dev",low.loc[low.role=="dev","variant_id"]),("test",high.variant_id)):
        members=[tuple(sorted(name.split(":"))) for name in ids]
        counts=np.array([sum(t in vocabulary for t in row) for row in members])
        pair_counts=np.array([sum(p in pairs for p in combinations(row,2)) for row in members])
        predicted={}
        for name in ["additive","interaction","boost"]:
            with np.load(OUT/"models"/f"{name}_scores.npz") as z:
                scores=pd.Series(z["score"],index=z["id"]).loc[ids].to_numpy()
            predicted[name]=int(len(np.unique(scores)))
        report[split]=dict(n=len(ids),with_seen_token=int((counts>0).sum()),with_seen_pair=int((pair_counts>0).sum()),
            observed_token_fraction=float(counts.sum()/sum(map(len,members))),distinct_predictions=predicted)
    (OUT/"results/feature_support.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__=="__main__":
    main()
