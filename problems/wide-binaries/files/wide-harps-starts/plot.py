"""Two diagnostics per run plus a close-up of the additional proposals."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import PercentFormatter
from pilot import rows


def main(src,out):
    records=rows(src/"check.csv")
    assert len(records)==80
    ink="#18324c"
    gray="#536a80"
    blue="#245b99"
    teal="#007662"
    red="#c54b18"
    violet="#7b5290"
    light="#dbe4ed"
    plt.rcParams.update({"font.size":11.5,"font.family":"DejaVu Sans","text.color":ink,
                         "xtick.color":gray,"ytick.color":gray,"axes.labelcolor":ink,
                         "axes.spines.right":False,"axes.spines.top":False,"axes.edgecolor":light})
    fig=plt.figure(figsize=(14,7.6),facecolor="white")
    def label(x,y,s,size=12,weight="normal",col=ink):
        fig.text(x,y,s,fontsize=size,fontweight=weight,color=col)
    label(.055,.925,"The gravity median can look right while orbit weights are wrong",20.5,"bold")
    label(.055,.854,"HARPS pair 1     /     200 walkers, 400,000 main sweeps, 8 seeds per setup     /     Every mark is one run",12.4,col=gray)
    label(.055,.767,"A   Stretch updates alone",14,"bold")
    label(.56,.767,"B   One extra proposal per sweep",14,"bold")
    a=fig.add_axes([.115,.28,.352,.423])
    b=fig.add_axes([.606,.28,.345,.423])
    def scatter(ax,subset,c,marker):
        x=np.array([float(r["median"]) for r in subset])
        y=100*np.array([float(r["acute_fraction"]) for r in subset])
        ax.scatter(x,y,c=c,edgecolors="white",linewidths=.6,alpha=.88,s=50,marker=marker,zorder=4)
    for name,col,marker in [("grid",red,"o"),("other",violet,"s"),("dispersed",blue,"^")]:
        scatter(a,[t for t in records if t["start"]==name and t["protocol"] in ("restart","continue")],col,marker)
    for ax in (a,b):
        ax.add_patch(Rectangle((.088,4.11),.012,1.14,facecolor="#d9f0e8",edgecolor=teal,lw=1.2))
        ax.grid(color=light,alpha=.7)
        ax.tick_params(length=0,pad=7)
        ax.yaxis.set_major_formatter(PercentFormatter(100,decimals=0))
        ax.set_xlabel(r"Posterior median of $\Gamma$",labelpad=10)
    a.set_ylabel("Positive acute inclination share",labelpad=10)
    a.set(xlim=(.05,.347),ylim=(-5,105))
    a.set_xticks([.05,.10,.15,.20,.25,.30])
    a.set_yticks([0,25,50,75,100])
    a.annotate("Grid start",(.306,93),(.206,82),weight="bold",color=red,
               arrowprops=dict(arrowstyle="-",lw=1,color=red))
    a.annotate("Dispersed start",(.096,6.7),(.116,32),weight="bold",color=blue,
               arrowprops=dict(arrowstyle="-",lw=1,color=blue))
    a.annotate("Opposite start",(.075,.7),(.186,10.3),weight="bold",color=violet,
               arrowprops=dict(arrowstyle="-",lw=1,color=violet))
    b.set(xlim=(.087,.101),ylim=(2.25,5.82))
    b.set_xticks([.088,.091,.094,.097,.100])
    b.set_yticks([3,4,5])
    scatter(b,[t for t in records if t["protocol"]=="weighted"],teal,"o")
    scatter(b,[t for t in records if t["protocol"]=="omitted"],red,"D")
    b.text(.094,5.44,"Weighted    24 / 24 inside both bounds",ha="center",color=teal,weight="bold",fontsize=10.9)
    b.text(.094,3.38,"Unweighted    0 / 8 inside both bounds",ha="center",color=red,weight="bold",fontsize=10.9)
    label(.055,.124,"A    Both continuation and restart are shown. Points overlap.",11.1,col=gray)
    label(.55,.124,"B    Expanded axes. Unweighted runs use the grid start.",11.1,col=gray)
    label(.055,.064,"The green rectangle bounds the target median and inclination share. A match on these summaries alone cannot establish convergence.",11.1,col=ink)
    fig.savefig(out,dpi=142)
    plt.close(fig)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
