"""Draw the membership and paired count contrast from the derived tables."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

from member_data import rows


def plot(source,out):
    flags={int(t["id"]):t for t in rows(source/"membership.csv")}
    eta={int(t["id"]):float(t["eta"]) for t in rows(source/"scores.csv") if t["input"]=="corrected"}
    prob={int(t["value"]):float(t["probability"]) for t in rows(source/"counts.csv")
          if t["selection"]=="st-v5" and t["input"]=="corrected"}
    ids=sorted((i for i,t in flags.items() if t["st"]!=t["v5"]),
               key=lambda k:(-int(flags[k]["st"]),k))
    assert len(ids)==8 and set(prob)==set(range(-4,5))
    ink="#17324b"
    gray="#50677c"
    light="#e2eaf0"
    teal="#007568"
    copper="#b94017"
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":ink,"font.size":12,
                         "axes.spines.top":False,"axes.spines.right":False,
                         "axes.spines.left":False,"axes.edgecolor":light,
                         "xtick.color":gray,"ytick.color":gray,"axes.labelcolor":ink})
    fig=plt.figure(figsize=(13.7,7.35),facecolor="white")
    def label(x,y,s,size=12,color=ink,bold=False):
        fig.text(x,y,s,fontsize=size,color=color,weight="bold" if bold else "normal")
    label(.045,.922,"Two lists of 36 wide binaries share 32 pairs",22,bold=True)
    label(.045,.862,"Hold velocities, masses and separations fixed to the corrected 75-pair catalog.",13,gray)
    label(.045,.775,"A    Which eight memberships differ?",14,bold=True)
    label(.608,.775,"B    Excess count above the threshold",14,bold=True)
    ax=fig.add_axes([.047,.252,.49,.465])
    ax.set_xlim(-1.07,1.66)
    ax.set_ylim(7.62,-1.0)
    ax.set_yticks([])
    ax.spines["bottom"].set_visible(False)
    ax.set_xticks([0,.5,1,1.5])
    for x,t in [(-.98,"ID"),(-.74,"ST"),(-.50,"v2"),(-.26,"v5"),(.8,"Speed / escape speed")]:
        ax.text(x,-.88,t,ha="center",va="center",weight="bold",fontsize=11)
    for y in [-.5,3.5,7.5]:
        ax.axhline(y,color="#becdda",lw=1)
    for x in [0,.5,1,1.5]:
        ax.plot([x,x],[-.5,7.5],color=ink if x==1 else light,lw=1.2,
                ls="--" if x==1 else "-",zorder=0)
    for j,i in enumerate(ids):
        ax.text(-.98,j,str(i),ha="center",va="center",weight="bold")
        for x,t in [(-.74,"st"),(-.50,"v2"),(-.26,"v5")]:
            active=int(flags[i][t])
            ax.scatter(x,j,s=68,marker="s",facecolor=ink if active else "white",
                       edgecolor=ink if active else "#bbcad4")
        c=copper if eta[i]>1 else teal
        ax.plot([0,eta[i]],[j,j],color=c,lw=3,alpha=.36)
        ax.scatter(eta[i],j,color=c,s=72,marker="D" if eta[i]>1 else "o",zorder=3)
        xpos=1.04 if .79<eta[i]<1 else eta[i]+.055
        ax.text(xpos,j,f"{eta[i]:.2f}",va="center",color=c,weight="bold",fontsize=11,
                bbox=dict(facecolor="white",edgecolor="none",pad=.3))
    label(.048,.165,"Filled square = included     •     ST = public reanalysis",11,gray)
    label(.048,.115,"v2 and v5 refer to the two Chae et al. table versions.",11,gray)
    label(.048,.063,"Escape speed uses projected separation.",11,gray)
    ax=fig.add_axes([.641,.284,.317,.406])
    x=np.arange(5)
    f=np.array([sum(v for j,v in prob.items() if j<=0),*(prob[k] for k in range(1,5))])
    ax.bar(x,f,width=.68,color=[gray,teal,teal,teal,teal],zorder=2)
    ax.set_ylim(0,.714)
    ax.set_xticks(x,["≤ 0","+1","+2","+3","+4"])
    ax.set_yticks([0,.2,.4,.6])
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.tick_params(axis="both",length=0,pad=6)
    ax.grid(axis="y",color=light)
    for j,y in enumerate(f):
        ax.text(j,y+.019,f"{y:.2%}" if y<.01 else f"{y:.1%}",weight="bold",ha="center",fontsize=11)
    ax.set_xlabel("Count for ST minus count for v5",labelpad=11)
    label(.609,.108,"Independent Gaussian velocity perturbations",11,gray)
    label(.609,.060,"shared across lists for each common pair.",11,gray)
    fig.savefig(out,dpi=150)
    plt.close(fig)


if __name__=="__main__":
    plot(*map(Path,sys.argv[1:]))
