"""Matched 36-pair products and the upper axis cutoff in pair 72."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from setup_data import rows

INK="#183351"
GRAY="#4b6581"
LIGHT="#d6e3ed"
TEAL="#00766a"
BRICK="#bd4c14"
PLUM="#82589f"


def main(src,path):
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":INK,
        "axes.labelcolor":INK,"axes.spines.top":False,"axes.spines.right":False,
        "xtick.color":GRAY,"ytick.color":GRAY,"axes.edgecolor":LIGHT})
    fig=plt.figure(figsize=(14,9.4))
    def note(x,y,t,n=11,c=INK,b=False):
        fig.text(x,y,t,fontsize=n,color=c,fontweight="bold" if b else "normal")
    def frame(box):
        a=fig.add_axes(box)
        a.grid(axis="y",color=LIGHT,lw=.7)
        a.set_axisbelow(True)
        return a
    note(.04,.934,"Semimajor axis choices at fixed measurements",22,b=True)
    note(.04,.889,"Chae v5 selection   /   36 binaries   /   thermal eccentricity model",13,GRAY)
    note(.04,.811,"A    Group median by model",14,b=True)
    note(.552,.811,"B    Group posterior curves",14,b=True)
    note(.04,.432,"C    Pair 72   /   Log-flat prior",14,b=True)
    note(.552,.432,"D    Pair 72   /   Mean shift",14,b=True)
    a=frame([.186,.552,.29,.224])
    b=frame([.61,.552,.355,.224])
    c=frame([.103,.178,.372,.218])
    d=frame([.678,.178,.287,.218])
    joint={r["method"]:float(r["median"]) for r in rows(src/"joint.csv") if r["group"]=="v5"}
    order=["mean_exact","primary_exact","free","flat_window","sharp","sharp_window","smooth_window"]
    labels=["Mean distance, exact","Primary distance, exact","Measured width",
            "Add window","Sharp weight","Sharp + window","Smooth + window"]
    colors=[GRAY,GRAY,TEAL,TEAL,BRICK,BRICK,PLUM]
    ref=joint["free"]
    a.axvline(ref,color=GRAY,lw=.95,ls=":")
    for n,key in enumerate(order):
        v=joint[key]
        a.plot([ref,v],[n,n],color=colors[n],lw=1.9)
        a.scatter(v,n,s=32,color=colors[n],zorder=3)
        a.text(v+.00065,n,f"{v:.6f}",va="center",color=colors[n],fontsize=10)
    a.set_yticks(range(len(order)),labels=labels)
    a.set_ylim(len(order)-.5,-.5)
    a.set_xlim(.095,.1148)
    a.set_xticks([.096,.100,.104,.108,.112])
    a.set_xlabel("Median Γ")
    def density(ax,file,tag,col,ls,name):
        t=rows(src/file)
        xx=np.array([float(q["Gamma"]) for q in t])
        yy=np.array([float(q[tag]) for q in t])
        ax.plot(xx,yy,lw=2.1,color=col,ls=ls,label=name)
    density(b,"groups.csv","v5_free",TEAL,"-","Log-flat")
    density(b,"groups.csv","v5_sharp",BRICK,"--","Sharp weight")
    density(b,"groups.csv","v5_smooth_window",PLUM,":","Smooth + window")
    b.set_xlim(0,.22)
    b.set_ylabel("Density in Γ")
    b.set_xlabel("Log gravity parameter Γ")
    b.legend(loc="upper right",frameon=False,fontsize=9.5)
    b.set_ylim(bottom=0,top=21.)
    density(c,"highlight.csv","id72_free",TEAL,"-","No window")
    density(c,"highlight.csv","id72_flat_window",BRICK,"--","Finite window")
    c.legend(loc="upper right",frameon=False,fontsize=10)
    c.set_xlim(-.38,.94)
    c.set_ylim(bottom=0)
    c.set_ylabel("Density in Γ")
    c.set_xlabel("Log gravity parameter Γ")
    for k,color in (("free",TEAL),("flat_window",BRICK)):
        t=next(x for x in rows(src/"single.csv") if x["method"]==k and x["id"]=="72")
        c.axvline(float(t["median"]),color=color,ls=":",lw=1.35)
    z=[t for t in rows(src/"components.csv") if t["id"]=="72"]
    d.axvline(0,color=GRAY,lw=.9)
    for j,(name,col) in enumerate([("within",TEAL),("between",BRICK),("total",INK)]):
        v=np.mean([float(r[name]) for r in z])
        d.barh(j,v,height=.37,color=col)
        d.text(v+.002 if v>0 else v-.002,j,f"{v:+.5f}",va="center",
               ha="left" if v>0 else "right",color=col,fontsize=10)
    d.set_yticks(range(3),labels=["Within fixed states","Change in weights","Combined"])
    d.set_xlim(-.094,.037)
    d.set_xticks([-.08,-.06,-.04,-.02,0.,.02])
    d.set_ylim(2.5,-.5)
    d.set_xlabel("Mean Γ with window minus without")
    note(.04,.083,"A–B   The reference uses primary distance, measured separation error and a log-flat semimajor axis prior.",11,GRAY)
    note(.04,.046,"C–D   Vertical dotted lines mark medians in C. D separates the conditional effect from changes in the distribution of other variables.",11,GRAY)
    fig.savefig(path,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
