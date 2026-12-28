"""Posterior intervals and sensitivity to omission of a single binary."""
from pathlib import Path
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LABELS={
    "bpl_code":"Axis prior  /  script width",
    "bpl_05":"Axis prior  /  5%",
    "bpl_005":"Axis prior  /  0.5%",
    "bpl_limit":"Axis prior  /  exact limit",
    "box_limit":"Constant in log a  /  finite range",
    "geo_n":"Local sight line",
    "geo_z":"Pole  /  no separation likelihood",
    "geo_z_code":"Pole  /  script width",
    "geo_z_05":"Pole  /  5%",
    "geo_z_005":"Pole  /  0.5%",
}


def draw(root,output):
    def rows(name):
        with (root/(name+".csv")).open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f))
    theme={k:{r["case"]:r for r in rows("convergence") if r["run"]==k}
           for k in ["main","targeted"]}
    archived={r["case"]:r for r in rows("archive")}
    influence=rows("omissions")
    ink,sea,red,grey="#16324B","#007867","#B64628","#546676"
    plt.rcParams.update({"font.size":10,"text.color":ink,"xtick.color":grey,"ytick.color":ink,
                         "axes.labelcolor":ink,"font.family":"DejaVu Sans"})
    fig=plt.figure(figsize=(12.7,6.9),facecolor="white")
    fig.text(.05,.926,"Which choices change the inferred gravity scale?",fontsize=19,weight="bold")
    fig.text(.05,.876,"36 wide binaries    /    same observed velocities and mass priors throughout",color=grey,fontsize=11)
    a=fig.add_axes([.248,.201,.325,.548])
    b=fig.add_axes([.67,.201,.284,.548])
    fig.text(.05,.793,"A    Posterior median and central 68% interval",weight="bold",size=12)
    fig.text(.615,.793,"B    Median after omitting one pair",weight="bold",size=12)
    for ax in (a,b):
        ax.tick_params(length=0,pad=7)
        ax.set_axisbelow(True)
        ax.grid(axis="x",color="#E7EDF0",lw=.8)
        ax.axvline(1,color=ink,ls="--",lw=1)
        ax.set_ylim(9.6,-.65)
        ax.set_xlabel("Gravity multiplier γ",labelpad=9)
        for s in ax.spines.values():
            s.set_visible(False)
        for y in [3.5,5.5]:
            ax.axhline(y,lw=.9,color="#DFE7ED")
    a.set_xlim(.7,2.09)
    b.set_xlim(.91,1.86)
    a.set_yticks(range(10),list(LABELS.values()))
    a.set_xticks([.8,1.,1.2,1.4,1.6,1.8,2.])
    b.set_xticks([1.,1.2,1.4,1.6,1.8])
    b.set_yticks([])
    for i,label in enumerate(LABELS):
        row=theme["main"][label]
        lo,m,hi=[float(row[k]) for k in ("q16","median","q84")]
        color=sea if i<6 else ink
        a.plot([lo,hi],[i,i],lw=2.1,color=color,solid_capstyle="round")
        a.scatter(m,i,s=40,color=color,zorder=4)
        if label in archived:
            a.scatter(float(archived[label]["archived50"]),i-.23,
                      s=34,marker="D",facecolors="white",edgecolors=red,lw=1.3,zorder=5)
        if label in theme["targeted"]:
            a.scatter(float(theme["targeted"][label]["median"]),i+.24,
                      s=28,marker="x",color=red,zorder=5)
        subset=[r for r in influence if r["case"]==label]
        assert len(subset)==36
        vals=np.array([float(r["median"]) for r in subset])
        special=np.array([r["omitted"]=="59" for r in subset])
        b.plot([m,m],[i-.29,i+.29],lw=1.8,color=ink,zorder=3)
        b.scatter(vals[~special],np.full(35,i),s=15,color=sea,alpha=.45,lw=0)
        b.scatter(vals[special],i,s=25,color=red,zorder=4)
        fig.text(.593,.751-(i+.65)*.548/10.25,f"{m:.3f}",ha="center",va="center",weight="bold",size=9)
    fig.text(.05,.075,"A     Open diamond = archived median     × = targeted direction sampling",color=grey,fontsize=9.6)
    fig.text(.615,.075,"B     Tick = all pairs     Orange dot = omit pair 59",color=grey,fontsize=9.6)
    fig.text(.05,.035,"The 1.0 reference line denotes the Newtonian normalization. Model sensitivity alone cannot establish a gravitational anomaly.",
             color=grey,fontsize=9.3)
    fig.savefig(output,dpi=145)
    plt.close(fig)


if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
