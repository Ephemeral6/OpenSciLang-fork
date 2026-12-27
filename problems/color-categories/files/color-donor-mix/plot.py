"""Visualize paired comparisons of the two sampling designs."""
from pathlib import Path
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(root,png):
    with (root/"language.csv").open(encoding="utf-8",newline="") as f:
        records=list(csv.DictReader(f))
    ink,sea,red,grey="#122F46","#007864","#BB4D2F","#536678"
    plt.rcParams.update({"text.color":ink,"xtick.color":grey,"ytick.color":grey,"font.size":10})
    fig=plt.figure(figsize=(11.6,5.8),facecolor="white")
    fig.text(.059,.9,"Choosing two languages from different regions lowers expected error",size=16,weight="bold")
    fig.text(.059,.843,"Same inclusion probabilities   /   79 target languages   /   600 neighboring pairs per target",size=10.5,color=grey)
    for j,(key,title,extreme) in enumerate([("mae","Expected error","Apinaye"),
                                             ("q90","90th percentile","Tifal"),
                                             ("max","Worst combination","Teribe")]):
        left=.077+.321*j
        ax=fig.add_axes([left,.202,.244,.475])
        values=np.sort([100*float(r[key+"_gain"]) for r in records])
        n=len(values)
        pos=sum(values>0)
        x=np.arange(n)
        ax.bar(x,values,width=.84,color=np.where(values<0,red,sea))
        ax.axhline(0,linewidth=.7,color=ink)
        ax.set_xlim(-.8,n-.2)
        ax.set_xticks([])
        ax.set_ylim(min(-.14,values.min()*1.24),max(.14,values.max()*1.25))
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#E9ECEE")
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        fig.text(left,.757,title,fontsize=12,weight="bold")
        fig.text(left,.706,f"{pos} lower",color=sea,weight="bold")
        fig.text(left+.093,.706,f"{n-pos} higher",color=red,weight="bold")
        median=np.mean(values)
        fig.text(left,.144,f"Mean change   {median:+.3f}",weight="bold",color=sea if median>0 else red)
        if j==0:
            ax.text(76,values[-1]+.025,extreme,ha="right",color=sea,size=9)
        elif j==2:
            ax.text(2,values[0]-.37,extreme,color=red,size=9)
        else:
            ax.text(4,-.087,extreme,color=red,size=9)
    fig.text(.059,.058,"Bars are sorted independently. Positive values mean less error with two regions. Units are MAE differences multiplied by 100.",
             color=grey,fontsize=9.5)
    fig.savefig(png,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
