"""Replay external paired-panel predictions and check the assay-specific control assignments."""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


def check_panel(work, downloads, fasta, ref, rbp="SSB", offsets=(500, 750, 1000)):
    name = {"SSB": "SSB_HEK293T_ecCLIP", "TROVE2": "TROVE2_GM12878_iCLIP"}[rbp]
    pos, neg = [pd.read_csv(work / f"{name}.{suffix}.tsv", sep="\t") for suffix in ("windows", "negatives")]
    np.testing.assert_array_equal(pos[["pair_id", "gene"]], neg[["pair_id", "gene"]])
    r = pd.concat([pos, neg], ignore_index=True)
    if not r.window_id.is_unique or not (r.end - r.start == 101).all():
        raise ValueError("Repeated or non-101 nt external windows")
    gene_for = r.set_index("window_id").gene.to_dict()
    tx = pd.read_csv(ref / "transcripts.tsv", sep="\t", usecols=["transcript_id","gene_id","basic"])
    tx_genes = dict(zip(tx.transcript_id, tx.gene_id))
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        folder = Path(tmp)
        bed = r[["chrom","start","end","window_id","pair_id","strand"]].copy()
        bed.to_csv(folder/"windows.bed", index=False, header=False, sep="\t")
        out = subprocess.check_output(["bedtools","getfasta","-tab","-name","-s","-fi",str(fasta),
                                       "-bed",str(folder/"windows.bed")],text=True)
        rebuilt = [(i.rsplit("(",1)[0], s.upper().replace("T","U")) for i,s in
                   (line.split("\t") for line in out.splitlines())]
        if rebuilt != list(zip(r.window_id, r.seq)):
            raise ValueError("FASTA strand/window bases disagree")
        bed["start"] += 50
        bed["end"] = bed.start + 1
        bed.to_csv(folder/"centres.bed", index=False, header=False, sep="\t")
        cmd = ["bedtools","intersect","-s","-wa","-wb","-a",str(folder/"centres.bed"),
               "-b",str(ref/"basic_transcripts.bed")]
        covered = set()
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
            for line in proc.stdout:
                row = line.rstrip().split("\t")
                if tx_genes[row[9]] != gene_for[row[3]]:
                    raise ValueError("Gene annotation includes a different BASIC gene")
                covered.add(row[3])
            if proc.wait() or covered != set(r.window_id):
                raise ValueError("Some external centres have no BASIC gene")
        if rbp == "TROVE2":
            for field in ("chrom", "strand", "exonic"):
                np.testing.assert_array_equal(pos[field], neg[field])
            if not (pos.start - neg.start).abs().isin(list(offsets)).all():
                raise ValueError("Local control was not drawn from a specified offset")
            anchors = pd.read_csv(downloads / "peak_centers/GM12878/windows.tsv", sep="\t").set_index("window_id")
            for field in ("chrom", "strand", "start", "end", "seq"):
                np.testing.assert_array_equal(pos[field], anchors.loc[pos.window_id, field])
            basic = set(tx.loc[tx.basic == 1, "transcript_id"])
            exon_ids = set()
            with subprocess.Popen(["bedtools", "intersect", "-s", "-wa", "-wb", "-a", str(folder/"centres.bed"),
                                   "-b", str(ref/"exons.bed")], stdout=subprocess.PIPE, text=True) as proc:
                for line in proc.stdout:
                    row = line.split("\t")
                    if row[9] in basic:
                        exon_ids.add(row[3])
                if proc.wait() or exon_ids != set(r.loc[r.exonic, "window_id"]):
                    raise ValueError("Inconsistent BASIC exon annotation")
            neg[["chrom","start","end","window_id","pair_id","strand"]].to_csv(
                folder/"negative_windows.bed",index=False,header=False,sep="\t")
            near = subprocess.check_output(["bedtools","window","-sm","-w","300","-a",str(folder/"negative_windows.bed"),
                                            "-b",str(work/"all_peaks.hg38.bed")])
            if near:
                raise ValueError("Local control window is too close to a deposited peak")
            return pos, neg
        bed.iloc[len(pos):].to_csv(folder/"negative.bed", index=False, header=False, sep="\t")
        raw = downloads/"rareseq-ecclip-SSB.bed.gz"
        with gzip.open(raw,"rt") as f:
            support = {(c[0],int(c[1]),c[5].strip()) for c in (l.split("\t") for l in f)}
        if not all((ch,st+50,sd) in support for ch,st,sd in zip(pos.chrom,pos.start,pos.strand)):
            raise ValueError("SSB centres do not agree with the deposited atlas")
        pending = {(c, start+50, strand) for c, start, strand in zip(neg.chrom, neg.start, neg.strand)}
        donors = pd.read_csv(downloads/"ecclip_panel_20261204.tsv", sep="\t").dropna(subset=["eclip_rbp"])
        for donor in donors.ecclip_rbp:
            if donor == "SSB":
                continue
            with gzip.open(downloads/"donors"/(donor+".bed.gz"), "rt") as bedfile:
                for line in bedfile:
                    fields = line.rstrip().split("\t")
                    pending.discard((fields[0], int(fields[1]), fields[5]))
        if pending:
            raise ValueError(f"{len(pending)} negatives lack a deposited other-RBP crosslink")
        nearby = subprocess.check_output(["bedtools","window","-sm","-w","300","-a",str(folder/"negative.bed"),
                                          "-b",str(raw)])
        if nearby:
            raise ValueError("An external negative lies within the 300 nt SSB exclusion")
    return pos, neg


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("work","downloads","fasta","reference"):
        p.add_argument("--"+field,type=Path,required=True)
    p.add_argument("--rbp", choices=["SSB","TROVE2"], default="SSB")
    p.add_argument("--offsets", type=int, nargs="+", default=[500, 750, 1000])
    args = p.parse_args()
    pos, neg = check_panel(args.work,args.downloads,args.fasta,args.reference,args.rbp,args.offsets)
    ids = pd.concat([pos,neg]).window_id.to_numpy()
    labels = np.repeat([1,0],len(pos))
    official = []
    masks = {}
    for enc in ["rnafm","rinalmo"]:
        directory = args.work / ("scores_"+enc)
        scores = pd.read_csv(directory/"scores.tsv",sep="\t").set_index(["source","fold","seed","subset"])
        for source in (f"{args.rbp}_HepG2", f"{args.rbp}_K562"):
            for fold in range(5):
                with np.load(directory/f"{source}.f{fold}.npz") as d:
                    np.testing.assert_array_equal(d["ids"],ids)
                    np.testing.assert_array_equal(d["label"],labels)
                    np.testing.assert_array_equal(d["novel"][:len(pos)],d["novel"][len(pos):])
                    if enc=="rnafm":
                        masks[source,fold] = d["novel"]
                    else:
                        np.testing.assert_array_equal(d["novel"],masks[source,fold])
                    for subset, mask in [("all",np.ones(len(ids),dtype=bool)),("novel_pairs",d["novel"])]:
                        y = labels[mask]
                        knn = d["knn"][mask]
                        nn_roc, nn_ap = roc_auc_score(y,knn), average_precision_score(y,knn)
                        for seed, head in enumerate(d["head"]):
                            h = head[mask]
                            values = [roc_auc_score(y,h),average_precision_score(y,h),nn_roc,nn_ap]
                            row = scores.loc[source,fold,seed,subset]
                            np.testing.assert_allclose(values,row[["head_auroc","head_ap","knn_auroc","knn_ap"]],
                                                       atol=1e-12,rtol=0)
                            assert 2*row.n_pairs == len(y)
                            official.append((enc,source,fold,seed,subset,int(row.n_pairs),*values))
    result = pd.DataFrame(official,columns=["encoder","source","fold","seed","subset","n_pairs",
                                            "head_auroc","head_ap","knn_auroc","knn_ap"])
    result["gain_ap"] = result.head_ap-result.knn_ap
    table = result.groupby(["encoder","source","subset"]).agg(
        head_ap=("head_ap","mean"),knn_ap=("knn_ap","mean"),gain_ap=("gain_ap","mean"),
        head_auroc=("head_auroc","mean"),knn_auroc=("knn_auroc","mean"),
        min_pairs=("n_pairs","min"),max_pairs=("n_pairs","max")).reset_index()
    table.to_csv(args.work/"source_summary.tsv",sep="\t",index=False)
    (args.work/"verification.json").write_text(json.dumps({
        "status":"passed","genes":int(pos.gene.nunique()),"pairs":len(pos),"stranded_windows_checked":len(ids),
        ("donor_supported_negatives" if args.rbp == "SSB" else "local_matched_controls"):len(neg),
        "sequences_observed_in_both_external_classes":len(set(pos.seq) & set(neg.seq)),
        "source_fold_encoder_comparisons":20,"source_seed_slice_metric_values_replayed":4*len(result)
    },indent=2)+"\n")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
