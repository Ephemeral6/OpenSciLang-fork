"""Draw only from published language-level summaries."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(path,output):
    def read(name):
        with (path/(name+".csv")).open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f))
    data=read("languages")
    summary={row["variant"]:row for row in read("summary")}
    joint={row["variant"]:row for row in read("joint_summary")}
    ink,sea,coral,gray,grid="#172F44","#007769","#BB4D32","#586A79","#E1E8EB"
    plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
                         "xtick.color":gray,"ytick.color":gray,"font.family":"DejaVu Sans"})
    fig=plt.figure(figsize=(12.4,7.35),facecolor="white")
    fig.text(.066,.938,"Does a person use their word more often near their own best example?",
             fontsize=17,weight="bold")
    fig.text(.066,.893,"World Color Survey   /   73 languages weighted equally   /   one code per language in A and B",
             fontsize=11,color=gray)

    def style(ax):
        for side in ax.spines.values():
            side.set_visible(False)
        ax.set_axisbelow(True)
        ax.tick_params(length=0,pad=6)
        ax.grid(axis="x",color=grid,linewidth=.8)
        ax.axvline(0,color=ink,linewidth=1)
    a=fig.add_axes([.11,.55,.36,.245])
    style(a)
    fig.text(.066,.818,"A    Self minus peers by chart distance",fontsize=12,weight="bold")
    for k in range(5):
        val=summary["common"+str(k)]
        x=float(val["gap"])*100
        color=sea if k==1 else gray
        a.plot([0,x],[k,k],lw=2,color=color)
        a.scatter([x],[k],s=50 if k==1 else 35,color=color,zorder=3)
        a.text(x+.11,k,f"{x:+.2f}",va="center",color=color,weight="bold" if k==1 else "normal")
    a.set(yticks=range(5),yticklabels=["Focus","1 step","2 steps","3 steps","4 steps"],
          xticks=[0,1,2,3],ylim=(4.55,-.55),xlim=(-.02,3.05))
    a.get_yticklabels()[1].set_color(sea)
    a.get_yticklabels()[1].set_weight("bold")
    a.set_xlabel("Gap in percentage points",labelpad=8)

    fig.text(.55,.818,"B    One-step gap varies across languages",fontsize=12,weight="bold")
    b=fig.add_axes([.565,.55,.39,.245])
    style(b)
    order=sorted(data,key=lambda t:float(t["gap"]))
    x=np.array([float(r["gap"])*100 for r in order])
    b.barh(range(len(x)),x,height=.86,color=np.where(x<0,coral,sea))
    b.set(xlim=(-21,18),yticks=[],xticks=[-20,-10,0,10],ylim=(-1,len(x)))
    b.text(-20,62,"28 lower",color=coral,weight="bold")
    b.text(-20,52,"45 higher",color=sea,weight="bold")
    b.text(17.5,4,"Maring   −19.33",color=coral,ha="right",fontsize=9)
    b.text(-1.5,69,"Ngäbere   +15.84",color=sea,ha="right",fontsize=9)
    b.set_xlabel("Gap in percentage points   /   one bar per language",labelpad=8)

    fig.text(.066,.395,"C    What changes when each person's naming chart stays intact across words?",fontsize=12,weight="bold")
    c=fig.add_axes([.206,.197,.70,.132])
    style(c)
    for j,key in enumerate(("first","all")):
        r=joint[key]
        p,q=100*float(r["reference_mean"]),100*float(r["observed"])
        c.plot([p,q],[j,j],color=sea,linewidth=2)
        c.scatter(p,j,color="white",edgecolor=sea,lw=1.5,s=60,zorder=4)
        c.scatter(q,j,color=sea,s=60,zorder=4)
        c.text(p-.08,j,f"{p:.2f}",ha="right",va="center",color=gray)
        c.text(q+.085,j,f"{q:.2f}    (+{q-p:.2f})",ha="left",va="center",color=sea,weight="bold")
    c.set(xlim=(0,4.2),ylim=(1.5,-.5),xticks=range(5),yticks=[0,1],
          yticklabels=["First-ranked word","All qualifying words"])
    fig.text(.206,.109,"Open circle = restricted reference mean     •     Filled circle = observed gap     •     Change in parentheses (points)",
             fontsize=9.5,color=gray)
    fig.text(.066,.047,"Only the focus row in A includes typical chips. Other rows remove all reported foci for that language and word. C is exploratory.",
             fontsize=9.4,color=gray)
    fig.savefig(output,dpi=155)
    plt.close(fig)


if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
