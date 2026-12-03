"""Build the two GFP paper figures and their exact source tables from archived summaries."""
import argparse
import json
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd

HERE=Path(__file__).resolve().parent
SCAFFOLDS=["avGFP","amacGFP","cgreGFP","ppluGFP2"]
COLORS=["#202d37","#007d73","#c3552d","#4779a7"]
MARKERS=["o","s","^","D"]
DASHES=["-","--","-.",":"]
mpl.rcParams.update({"pdf.fonttype":42,"svg.fonttype":"none","font.family":"DejaVu Sans","font.size":9,
                     "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#667782","axes.labelcolor":"#283743"})


def read(path):
    return json.loads(path.read_text())


def save(fig, name, folder):
    for ext in ("pdf","svg","png"):
        fig.savefig(folder/f"{name}.{ext}",dpi=300,bbox_inches="tight",pad_inches=.08)
    plt.close(fig)


def make(results, folder):
    cohorts=[]
    pilots=[]
    for gene in SCAFFOLDS:
        root=results if gene=="avGFP" else results/gene
        data=read(root/"results.json")
        for name,row in data["panels"].items():
            arm=row["selected"]
            v=row["arms"][arm]
            elite=v.get("elite",data.get("elite"))
            cohorts.append(dict(scaffold=gene,panel=name,arm=arm,n=data["n_test"],prefix=v["prefix"],elite=elite,hits=v["hits"],
                                measured_pct=100*v["prefix"]/data["n_test"],coverage_pct=100*v["hits"]/elite))
        if gene!="avGFP":
            main=read(root/"pilot_summary.json")
            extra=read(root/"matched_alpha.json")
            for policy in ("gate","single_ridge","single_cnn","fixed05_ridge","fixed05_cnn"):
                record=main[policy] if policy in main else extra[policy]
                pass_n=record.get("pass_coverage",record.get("coverage_count"))
                cost=record.get("median_total_cost",record.get("median_cost"))
                pilots.append(dict(scaffold=gene,policy=policy,pass_draws=pass_n,frequency_pct=pass_n/2,
                                   median_cost_pct=100*cost,median_coverage_pct=100*record["median_coverage"]))
    d,p=pd.DataFrame(cohorts),pd.DataFrame(pilots)
    d.to_csv(folder/"screening_source.csv",index=False)
    p.to_csv(folder/"pilot_source.csv",index=False)
    fig,axes=plt.subplots(1,2,figsize=(7.0,3.05))
    fig.subplots_adjust(bottom=.31,wspace=.36,top=.87)
    for i,gene in enumerate(SCAFFOLDS):
        names=["original_dev" if gene=="avGFP" else "order2_matched","order3_matched","order4_matched"]
        sub=d[d.scaffold==gene].set_index("panel").loc[names]
        for ax,metric in zip(axes,["measured_pct","coverage_pct"]):
            ax.plot(range(3),sub[metric],color=COLORS[i],linestyle=DASHES[i],marker=MARKERS[i],
                    markersize=4.8,lw=1.65,label=gene,zorder=3)
    for ax,title in zip(axes,["a   Fraction of inventory screened","b   Bright variants recovered"]):
        ax.set_title(title,loc="left",fontsize=10,weight="bold",pad=9)
        ax.set_xticks([0,1,2],["Low","Third","Fourth"])
        ax.set_xlim(-.12,2.12)
        ax.set_xlabel("Calibration mutation order")
        ax.grid(axis="y",color="#dee4e6",linewidth=.5)
    axes[0].set_ylabel("Inventory measured (%)")
    axes[0].set_ylim(0,100)
    axes[1].set_ylabel("Elite coverage (%)")
    axes[1].set_ylim(78,101)
    axes[1].axhline(90,color="#535d65",lw=.8,ls="--")
    axes[1].text(.93,90.7,"90% target",ha="right",fontsize=7.3,color="#515960")
    fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",ncol=4,frameon=False,bbox_to_anchor=(.5,-.01))
    save(fig,"screening",folder)
    fig,axes=plt.subplots(1,2,figsize=(7.0,3.05),sharey=True)
    fig.subplots_adjust(left=.15,bottom=.27,top=.87,wspace=.18)
    for j,policy in enumerate(["gate","single_ridge","fixed05_ridge"]):
        subset=p[p.policy==policy].set_index("scaffold").loc[SCAFFOLDS[1:]]
        dy=[.16,0,-.16][j]
        for ax,field in zip(axes,["median_cost_pct","frequency_pct"]):
            ax.scatter(subset[field],[2+dy,1+dy,dy],color=["#246b85","#bf5929","#27353c"][j],
                       marker=["o","s","x"][j],s=[35,31,37][j],zorder=3,lw=1.3,
                       label=["Gate (0.05 per arm)","Ridge (0.10)","Ridge (0.05)"][j])
    axes[0].set_yticks([2,1,0],SCAFFOLDS[1:])
    for ax,title,xlabel in zip(axes,["a   Total measurement cost","b   Reliability across pilot draws"],
                            ["Median fraction measured (%)","Draws recovering ≥90% of elites (%)"]):
        ax.set_title(title,loc="left",fontsize=10,weight="bold",pad=9)
        ax.set_xlabel(xlabel)
        ax.set_ylim(-.45,2.45)
        ax.set_xlim(0,102)
        ax.grid(axis="x",color="#dee4e6",linewidth=.6)
    axes[0].axvline(80,color="#667782",ls="--",lw=.8)
    axes[1].axvline(90,color="#667782",ls="--",lw=.8)
    fig.legend(*axes[0].get_legend_handles_labels(),loc="lower center",ncol=3,frameon=False,bbox_to_anchor=(.5,-.01),fontsize=8)
    save(fig,"pilot",folder)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results",type=Path)
    parser.add_argument("--out",type=Path,default=HERE)
    args=parser.parse_args()
    make(args.results,args.out)
