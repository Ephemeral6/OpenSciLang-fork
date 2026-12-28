"""Angle representation, empirical tail mass and full-CDF comparisons."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter,MaxNLocator
from matplotlib.lines import Line2D

from paired import IDS,MOVES,SHIFTS,rows,BASE

INK="#162f4a"
GRAY="#4a6682"
LIGHT="#d6e3ec"
PALETTE=("#c4501c","#8052a3","#00766d")
LABEL=("Stretch","With copy moves","With orbit proposals")


def main(src,dest):
    runs=rows(src/"runs.csv")
    saved=rows(src/"common.csv")
    laws=rows(src/"laws.csv")
    cross=rows(src/"cross.csv")
    expected=rows(BASE/"wide-harps-tails"/"integrated.csv")
    fixed=rows(src/"fixed.csv")
    n=len(runs)//36
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11.5,"text.color":INK,
            "axes.labelcolor":INK,"axes.spines.top":False,"axes.spines.right":False,
            "xtick.color":GRAY,"ytick.color":GRAY,"axes.edgecolor":LIGHT})
    fig=plt.figure(figsize=(14.3,10.6))
    txt=lambda x,y,t,n=11,c=INK,b=False:fig.text(x,y,t,fontsize=n,color=c,fontweight="bold" if b else "normal")
    txt(.042,.936,"Same starting orbits, four ways to write the angles",22,b=True)
    txt(.042,.893,f"{n} matched seed sets per binary     /     200 walkers     /     400,000 sweeps per run",13,GRAY)
    txt(.042,.821,"A    Pair 17   /   Change at restart",14,b=True)
    txt(.529,.821,"B    Pair 22   /   Nonnegative tail",14,b=True)
    txt(.042,.442,"C    Distance from the full posterior",14,b=True)
    txt(.529,.442,"D    Combined high group   /   24 pairs",14,b=True)
    def panel(left,top):
        a=fig.add_axes([left,top,.371,.218])
        a.grid(axis="y",color=LIGHT,lw=.7)
        a.set_axisbelow(True)
        return a
    a=panel(.108,.573)
    b=panel(.598,.573)
    c=panel(.108,.196)
    d=panel(.598,.196)
    def marks(ax,at,y,width,color,symbol="o",size=23):
        x=np.linspace(-width,width,len(y))+at
        ax.scatter(x,y,s=size,marker=symbol,facecolors="white",edgecolors=color,lw=1.2,
                   alpha=.95,zorder=3)
    for j,s in enumerate(SHIFTS):
        def from17(source):
            return [float(t["median"]) for t in source if int(t["pilot"])==17 and
                    t["translation"]==s and t.get("move","stretch")=="stretch"]
        marks(a,j-.113,from17(runs),.072,PALETTE[0])
        marks(a,j+.113,from17(saved),.072,PALETTE[1],"s")
        v=float(next(t["median"] for t in laws if int(t["pilot"])==17 and t["turn"]!="sector" and
                     int(t["turn"])==[2,1,1,0][j]))
        a.plot([j-.29,j+.29],[v,v],color=INK,lw=1.8)
    a.set_ylim(-.14,.13)
    a.set_ylabel("Stretch median Γ")
    a.set_xticks(range(4),labels=["Original","ω − 360°","ν − 360°","Both − 360°"])
    a.set_xlim(-.55,3.55)
    key=[Line2D([],[],ls="",marker=m,color=color,mfc="white") for m,color in zip(("o","s"),PALETTE)]
    key.append(Line2D([],[],lw=1.8,color=INK))
    a.legend(key,["Native coordinates","Shift bounds only","Conditional prediction"],
             frameon=False,fontsize=9.5,loc="upper left",handlelength=1.2)
    ref=float(next(t["p0"] for t in expected if t["sample"]=="full" and t["pilot"]=="22"))
    g=float(next(t["median"] for t in fixed if t["source"]=="integral" and t["group"]=="high"))
    b.axhline(100*ref,color=INK,lw=1.35,ls="--")
    d.axhline(g,color=INK,lw=1.35,ls="--")
    for k,move in enumerate(MOVES):
        for j,i in enumerate((17,22,1)):
            sub=[t for t in runs if int(t["pilot"])==i and t["move"]==move]
            marks(c,j+.24*(k-1),[float(t["cdf_full"]) for t in sub],.091,PALETTE[k],size=12)
            if i==22:
                marks(b,k,[100*float(t["p0"]) for t in sub],.28,PALETTE[k],size=19)
        selected=[q for q in cross if q["source"]=="integral" and q["move"]==move]
        assert len(selected)==n*16
        # Each column in a color shows the 16 combinations for one seed.
        for j in range(n):
            z=[float(q["median"]) for q in selected if int(q["rep"])==j and q["defined"]=="1"]
            if not z:
                continue
            x=k+.078*(j-(n-1)/2)
            d.plot([x,x],[min(z),max(z)],color=PALETTE[k],lw=1.6)
            d.scatter(x,np.median(z),s=20,marker="o",color=PALETTE[k],zorder=3)
    for ax in [b,d]:
        ax.set_xlim(-.51,2.51)
        ax.set_xticks(range(3),labels=["Stretch","Add copy move","Add orbit proposal"])
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5))
    b.set_ylabel("Draws with Γ ≥ 0  (%)")
    d.set_ylabel("High-group median Γ")
    c.set_ylabel("Max. cumulative probability gap")
    c.set_yscale("log")
    ticks=[.001,.003,.01,.03,.1,.3,1.]
    c.yaxis.set_major_locator(FixedLocator(ticks))
    c.yaxis.set_major_formatter(FixedFormatter(["0.001","0.003","0.01","0.03","0.1","0.3","1"]))
    c.set_ylim(min(c.get_ylim()[0],.0008),1.1)
    c.set_xticks(range(3),labels=["Pair 17","Pair 22","Pair 1"])
    handles=[Line2D([],[],color=u,ls="",marker="o",markersize=6) for u in PALETTE]
    fig.legend(handles,LABEL,loc="center",bbox_to_anchor=(.29,.124),frameon=False,
               fontsize=10,ncol=3,columnspacing=1.4,handlelength=.9)
    txt(.042,.075,"A–C   Points correspond to runs. Dashed lines in B and D show the full integral. C uses a 0.001 grid in Γ.",11,GRAY)
    txt(.042,.039,"D   Each dot and line gives the median and range over defined angle combinations for one seed, with 22 other curves fixed.",11,GRAY)
    fig.savefig(dest,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
