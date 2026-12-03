"""Count reachable one-edit calibration and training neighbors for fluorescence inventories."""
import json
import re
from collections import Counter
import pandas as pd
import numpy as np
from evaluate import GFP, OUT
from orthologs import ROOT, BASE, STEMS, read_rows


def normal(name):
    return frozenset(name.split(":"))


def neighbors(test, four):
    catalog = {normal(name) for name in four}
    total = 0
    for name in test:
        muts=normal(name)
        if len(muts)==5 and any(muts-{m} in catalog for m in muts):
            total+=1
    return total


def main():
    original=pd.read_csv(GFP/"learner/low_order_labeled.csv").query("role=='train'")
    train=original.mutated_sequence.to_list()
    consensus="".join(Counter(col).most_common(1)[0][0] for col in zip(*train))
    assert max(sum(a!=b for a,b in zip(seq,consensus)) for seq in train)<=2
    high=pd.read_csv(GFP/"learner/high_order_sequences.csv").variant_id.to_list()
    middle=pd.read_csv(GFP/"evaluator/pressure_excluded_manifest.csv").query("order==4").variant_id.sort_values().to_numpy()
    keep=np.random.default_rng(20261203).choice(len(middle),1410,replace=False)
    report={"avGFP":{"n_test":len(high),"one_edit_from_matched_order4":neighbors(high,middle[keep]),
                     "one_edit_from_full_order4":neighbors(high,middle)}}
    raw=pd.read_csv(ROOT/BASE,keep_default_na=False)
    for gene in STEMS:
        frame,_=read_rows(gene)
        test=frame.query("order>=5")
        four=frame.loc[frame.order==4,"variant_id"].sort_values().to_numpy()
        keep=np.random.default_rng(20261203).choice(len(four),1410,replace=False)
        close=[]
        for seq in test.mutated_sequence:
            if len(seq)!=len(consensus) or sum(a!=b for a,b in zip(seq,consensus))>3:
                continue
            close.append(min(sum(a!=b for a,b in zip(seq,s)) for s in train))
        excluded=raw.loc[(raw.gene==STEMS[gene]) & (~raw.aa_genotype_native.isin(frame.variant_id))]
        bad=Counter()
        for name in excluded.aa_genotype_native:
            tokens=[t for t in name.split(":") if not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY][0-9]+[ACDEFGHIKLMNPQRSTVWY]",t)]
            key="stop substitution" if any(t.endswith("*") for t in tokens) else "other nonstandard"
            bad[key]+=1
        report[gene]=dict(n_test=len(test),one_edit_from_matched_order4=neighbors(test.variant_id,four[keep]),
            one_edit_from_full_order4=neighbors(test.variant_id,four),exact_source_train=close.count(0),
            one_edit_from_source_train=close.count(1),excluded_record_classes=dict(bad))
    (OUT/"data_quality.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))


if __name__=="__main__":
    main()
