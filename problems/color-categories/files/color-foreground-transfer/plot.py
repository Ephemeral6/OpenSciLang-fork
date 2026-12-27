"""Two diagnostics for the improvement in held-out absolute error."""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter
import numpy as np

ink,teal,rust,blue,gray="#132d46","#007867","#b5441c","#43659a","#566c82"


def load(d,name):
    with (d/name).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def plot(d,out):
    errors = load(d, "errors.csv")
    draws = load(d,"draws.csv")
    gains = {(r["map"],r["test"]): float(r["gain"])*1000 for r in errors}
    fig,(a,b) = plt.subplots(1,2,figsize=(12.4,5.7),gridspec_kw={"width_ratios":[1.15,1]})
    fig.subplots_adjust(left=.117,right=.965,bottom=.23,top=.747,wspace=.27)
    for ax in (a,b):
        ax.set_axisbelow(True)
        ax.grid(axis="x",lw=.85,color="#dce4eb")
        ax.axvline(0,color=gray,lw=1.15)
        ax.tick_params(length=0,colors=gray,labelsize=10,pad=7)
        for s in ax.spines.values():
            s.set_visible(False)
    labels=[("exact","Munsell match",teal,"o"),("listed","Listed code",blue,"s"),
            ("expanded","All listed",rust,"^")]
    tests=["main","omit_chips","omit_sector"]
    for z,(k,name,color,marker) in enumerate(labels):
        for j,t in enumerate(tests):
            y=2-j+(1-z)*.19
            x=gains[k,t]
            a.plot([0,x],[y,y],color=color,linewidth=2,alpha=.7)
            a.scatter(x,y,color=color,marker=marker,s=50,zorder=5)
            a.text(x+(.33 if x>=0 else -.33),y,f"{x:+.2f}",color=color,fontsize=9,
                   ha="left" if x>=0 else "right",va="center",weight="bold")
    a.set_yticks([2,1,0],["Language", "Language and\nboth chips", "Language and\nhue sector"])
    a.set_xlim(-14,6)
    a.set_xticks([-12,-8,-4,0,4])
    a.set_ylim(-.52,2.48)
    a.set_title("What was held out?",loc="left",color=ink,weight="bold",pad=15,fontsize=13)
    a.legend(handles=[Line2D([0],[0],marker=m,color=c,ls="none",label=n)
                      for k,n,c,m in labels],loc="upper center",bbox_to_anchor=(.47,-.14),
             ncol=3,fontsize=9.5,labelcolor=ink,frameon=False,handletextpad=.15,columnspacing=1.1)
    for scheme,color,label in [("distance",blue,"Shuffle pairs within distance bands"),
                                ("row",rust,"Shuffle chips within rows")]:
        v=[1000*float(r["gain"]) for r in draws if r["map"]=="exact" and r["permutation"]==scheme]
        bins=np.arange(-2,9.0001,.15)
        counts,_=np.histogram(v,bins)
        b.stairs(counts/len(v),bins,color=color,fill=True,alpha=.24)
        b.stairs(counts/len(v),bins,color=color,linewidth=1.5,label=label)
    obs=gains["exact","main"]
    b.axvline(obs,color=teal,lw=2.3)
    b.text(obs+.16,b.get_ylim()[1]*.82,"Observed\n+3.41",weight="bold",color=teal,fontsize=10)
    b.set_xlim(-.75,9.05)
    b.set_xticks([0,2,4,6,8])
    b.yaxis.set_major_formatter(FuncFormatter(lambda v,p:f"{v:.0%}"))
    b.set_title("Share of shuffled fits per interval",loc="left",color=ink,weight="bold",pad=15,fontsize=13)
    b.legend(loc="upper center",bbox_to_anchor=(.5,-.105),frameon=False,fontsize=9.5,labelcolor=ink)
    fig.text(.052,.92,"Does foreground frequency improve predictions?",fontsize=16,weight="bold",color=ink)
    fig.text(.052,.86,"Both horizontal axes show the decrease in mean absolute error, multiplied by 1,000. Positive values favor adding foreground frequency.",
             color=gray,fontsize=10)
    fig.savefig(out,dpi=145,metadata={"Software":"Matplotlib"})


if __name__ == "__main__":
    plot(*map(Path,sys.argv[1:]))
