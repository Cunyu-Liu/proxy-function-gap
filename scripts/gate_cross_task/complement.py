"""Post-result diagnosis of pilot-versus-remainder utility differences in the two engineering pools."""
import json
import numpy as np
from scipy.stats import spearmanr
from run import RESULTS, inputs
from policy import utility


def gap(rows):
    y=rows.label.to_numpy()
    return utility(y,rows.primary.to_numpy())-utility(y,rows.fallback.to_numpy())


def main():
    report={}
    for name in ("concrete","airfoil"):
        dev, target=inputs(name)
        values=[]
        scale=target.label.std(ddof=0)
        for seed in range(200):
            rng=np.random.default_rng(seed)
            rng.choice(len(dev),200,replace=False)
            i=rng.choice(len(target),200,replace=False)
            values.append([gap(target.iloc[i])/scale,gap(target.drop(i))/scale])
        pilot,rest=np.array(values).T
        whole=gap(target)/scale
        report[name]=dict(target_n=len(target),pilot_fraction=200/len(target),full_gap_sd=whole,
            pilot_rest_spearman=float(spearmanr(pilot,rest).statistic),
            pilot_gap_q10_50_90=np.quantile(pilot,[.1,.5,.9]).tolist(),rest_gap_q10_50_90=np.quantile(rest,[.1,.5,.9]).tolist(),
            pilot_rest_opposite=int(np.sum((pilot>0)!=(rest>0))),rest_differs_full=int(np.sum((rest>0)!=(whole>0))))
    (RESULTS/"engineering_complement.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__=='__main__':
    main()
