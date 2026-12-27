"""The color ribbon uses the archive's representative RGB values at edge starts."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np

from distances import BINS, TRAIN, DEMO, FAMILY, load

navy, blue, orange, gray = "#102e49","#007c79","#bb482a","#526a7b"


def plot(table,directory,output):
    _, palette = load(table)
    def read(name):
        with (directory/name).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))
    d = {k:np.zeros(36) for k in FAMILY}
    for r in read("edges.csv"):
        d[r["language"]][int(r["edge"])] = float(r["E5"])
    donor = np.mean([d[k] for k in TRAIN],axis=0)
    target = [k for k in FAMILY if k not in DEMO]
    groups = sorted({FAMILY[t] for t in target})
    test = np.mean([np.mean([d[k] for k in target if FAMILY[k]==g],axis=0) for g in groups],axis=0)
    top = sorted(np.argsort(donor)[-3:])
    inclusion = np.zeros(36)
    for r in read("sampling.csv"):
        inclusion[int(r["edge"])] += .5*float(r["inclusion"])
    fig,(a,b,c) = plt.subplots(3,1,figsize=(11.6,6.1),height_ratios=[3.3,.28,1.8])
    fig.subplots_adjust(left=.078,right=.974,top=.90,bottom=.13,hspace=.19)
    for ax in (a,b,c):
        ax.set_xlim(-.5,35.5)
        ax.set_axisbelow(True)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.tick_params(length=0, colors=gray, labelsize=9)
        if ax!=b:
            ax.grid(axis="y",color="#dfe6ef",lw=.8)
        if ax!=c:
            ax.set_xticks([])
    for j in top:
        a.axvspan(j-.44,j+.44,color="#f8e8e2")
        a.text(j,.925,str(j),ha="center",color=orange,weight="bold",fontsize=11)
    for k in target:
        a.plot(BINS,d[k],lw=.6,c="#58788f",alpha=.13)
    a.plot(BINS,donor,c=navy,label="Chinese and Korean",lw=2.1,marker="o",ms=3)
    a.plot(BINS,test,c=blue,label="16 held-out languages, groups weighted equally",
           lw=2.1,marker="o",ms=3)
    a.set_ylim(-.01,1)
    a.legend(ncol=2,loc="lower left",frameon=False,fontsize=9.5,labelcolor=navy)
    a.set_ylabel("Expected distance",color=gray)
    a.set_title("Where term frequencies change most, with five responses per bin",
                loc="left",fontsize=14,weight="bold",color=navy,pad=12)
    b.imshow(np.array([palette],dtype=np.uint8),aspect="auto",interpolation="nearest",
             extent=(-.5,35.5,0,1))
    b.set_yticks([])
    c.bar(BINS,inclusion,color=[orange if j in top else "#83a2b9" for j in BINS],width=.77)
    for j in top:
        c.text(j,inclusion[j]+.036,f"{inclusion[j]:.1%}",ha="center",c=orange,weight="bold",fontsize=10)
    c.set_ylim(0,.75)
    c.set_yticks([0,.2,.4,.6])
    c.yaxis.set_major_formatter(PercentFormatter(1,0))
    c.set_xticks(BINS)
    c.set_ylabel("Top-three inclusion",color=gray)
    c.set_xlabel("Starting bin of each edge. Edge 35 returns to bin 0.",color=gray,labelpad=10)
    fig.savefig(output,dpi=160,metadata={"Software":"Matplotlib"})


if __name__ == "__main__":
    plot(*map(Path,sys.argv[1:]))
