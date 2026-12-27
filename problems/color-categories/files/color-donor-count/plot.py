"""Expected errors, actual win rates and route-specific thresholds."""
from pathlib import Path
import csv
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np


def draw(root,output):
    def read(name):
        with (root/(name+".csv")).open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f))
    ink,sea,red,grey="#183149","#007662","#B75132","#536779"
    plt.rcParams.update({"font.size":10,"text.color":ink,"xtick.color":grey,"ytick.color":grey,
                         "axes.labelcolor":ink,"font.family":"DejaVu Sans"})
    fig=plt.figure(figsize=(12.1,7.45),facecolor="white")
    fig.text(.063,.932,"How many donor languages beat a visual prediction?",size=18,weight="bold")
    fig.text(.063,.884,"One sample of languages per chart    /    79 target languages    /    600 neighboring pairs",color=grey,size=11)
    fig.text(.063,.807,"A    Average error crosses two benchmarks",size=12,weight="bold")
    fig.text(.57,.807,"B    The answer depends on the regions",size=12,weight="bold")
    ax=fig.add_axes([.10,.49,.39,.27])
    p=fig.add_axes([.10,.153,.39,.19])
    for a in [ax,p]:
        a.set_axisbelow(True)
        a.tick_params(length=0,pad=6)
        for edge in a.spines.values():
            edge.set_visible(False)
        a.grid(axis="y",color="#EBEEF2")
    rows=[r for r in read("curves") if r["level"]=="all"]
    for key,label,c in [("visual","Linear",red),("kernel","Gaussian",ink)]:
        score=float(rows[0][key])
        ax.axhline(score,color=c,ls="--",lw=1.3)
        ax.text(14,score+.0016,label+"  "+f"{score:.4f}",color=c,ha="right",fontsize=9)
    mae=[float(r["mae"]) for r in rows]
    ax.plot(range(1,15),mae,color=sea,lw=2.4,marker="o",markersize=4)
    for i in [2,4]:
        ax.scatter(i,mae[i-1],color="white",edgecolor=sea,s=68,lw=2,zorder=3)
    ax.set(xticks=range(1,15),xlim=(.6,14.4),ylim=(.117,.158),
           yticks=np.arange(.12,.16,.01),ylabel="Expected MAE")
    fig.text(.063,.372,"C    Chance of lower error for a random target language",size=11,weight="bold")
    prob=np.array([float(r["win_probability"]) for r in rows[:7]])*100
    p.bar(np.arange(1,8),prob,width=.69,color=[grey]+[sea]*6)
    for j,x in enumerate(prob):
        p.text(j+1,x+3,f"{x:.1f}%",size=9,ha="center")
    p.set(ylim=(0,100),yticks=[0,50,100],xticks=range(1,8),ylabel="Win rate (%)",xlabel="Donor languages sampled")
    p.axhline(50,color="#8E9EAB",ls=":",lw=1.2)
    b=fig.add_axes([.63,.265,.30,.445])
    b.set_xlim(0,4)
    b.set_ylim(4,0)
    b.axis("off")
    groups=["AF","AP","NC","SA"]
    rr={(r["target"],r["source"]):r for r in read("thresholds") if r["level"]=="route"}
    pairs={(r["target"],r["source"]):r for r in read("subsets") if r["k"]=="2"}
    for i,t in enumerate(groups):
        b.text(-.09,i+.5,t,ha="right",va="center",weight="bold")
        b.text(i+.5,-.13,t,ha="center",va="center",weight="bold")
        for j,g in enumerate(groups):
            if t==g:
                b.text(j+.5,i+.5,"—",color=grey,ha="center",va="center")
                continue
            k=int(rr[t,g]["first"])
            r=pairs[t,g]
            win=100*int(r["wins"])/int(r["count"])
            b.add_patch(Rectangle((j+.016,i+.016),.968,.968,color="#DBF0EA" if k==2 else "#F9E5DE",lw=0))
            b.text(j+.5,i+.385,str(k),size=16,weight="bold",color=sea if k==2 else red,
                   ha="center",va="center")
            b.text(j+.5,i+.72,f"{win:.1f}%",size=9.5,ha="center",va="center")
    fig.text(.784,.758,"Donor region",color=grey,ha="center")
    fig.text(.572,.49,"Target region",rotation=90,color=grey,va="center")
    fig.text(.578,.21,"Bold   /   first size with lower expected error",size=9.3,weight="bold")
    fig.text(.578,.171,"Below   /   share of 2-language sets that beat the",size=9.4,color=grey)
    fig.text(.578,.141,"linear baseline on the target region’s mean error",size=9.4,color=grey)
    fig.text(.063,.037,"AF   Africa       AP   Asia and Oceania       NC   North and Central America       SA   South America       •       B and C use the linear baseline",
             color=grey,size=9.2)
    fig.savefig(output,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
