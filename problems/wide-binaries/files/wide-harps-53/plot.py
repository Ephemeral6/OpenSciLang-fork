"""One archived binary, full posterior and conditional comparison."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from harps import rows


def draw(src,dest):
    sectors=rows(src/"sectors.csv")
    h=rows(src/"sector_bins.csv")
    cdf=rows(src/"cdf.csv")
    mass={(t["sample"],t["sector"]):float(t["fraction"]) for t in sectors}
    ink="#142e47"
    te="#00786a"
    red="#bc491f"
    gray="#50667a"
    pale="#d9e4ea"
    plt.rcParams.update({"font.size":11.7,"text.color":ink,"font.family":"DejaVu Sans",
                         "xtick.color":gray,"ytick.color":gray,"axes.labelcolor":ink,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":pale})
    fig=plt.figure(figsize=(14.6,7.7),facecolor="white")
    def label(x,y,s,size=12,bold=False,color=ink):
        fig.text(x,y,s,fontsize=size,fontweight="bold" if bold else "normal",color=color)
    label(.048,.92,"One inclination range accounts for almost all archived draws",21,True)
    label(.048,.857,"HARPS pair 1    /    later ID 53     •     Comparison using the published thermal prior and signed inclination",13,False,gray)
    label(.048,.741,"A   Share in each range",14,True)
    label(.392,.741,"B   All inclinations",14,True)
    label(.709,.741,"C   Only 0° < i < 90°",14,True)
    ax=fig.add_axes([.121,.287,.192,.383])
    columns=[("archive","Archive",red),("model","Integrated model",te)]
    names=["pos_acute","pos_obtuse","neg_acute","neg_obtuse"]
    y=np.arange(4.)
    for side,(sample,name,col) in enumerate(columns):
        a=np.array([mass.get((sample,z),0.) for z in names])
        loc=y+.167*(2*side-1)
        ax.barh(loc,a,color=col,height=.27,zorder=2)
        for x,v in zip(a,loc):
            ax.text(x+.031,v,format(x,".2%") if x else "0%",weight="bold",fontsize=10,
                    color=col,va="center")
    ax.set_xlim(0,1.33)
    ax.set_ylim(3.55,-.6)
    ax.set_yticks(y,["0° to 90°","90° to 180°","−90° to 0°","−180° to −90°"],fontsize=10.5)
    ax.set_xticks([0,.5,1.])
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.tick_params(length=0,pad=5)
    ax.grid(axis="x",color=pale)
    ax.set_xlabel("Fraction of posterior",labelpad=10)
    for left,part in [(.401,"all"),(.721,"pos_acute")]:
        a=fig.add_axes([left,.287,.235,.383])
        for k,(source,name,color) in enumerate(columns):
            subset=[v for v in h if v["sample"]==source and v["sector"]==part]
            x=np.array([float(v["right"]) for v in subset])
            y=np.cumsum([float(v["mass"]) for v in subset])
            a.plot(x,y,color=color,lw=3 if not k else 2.2,ls="-" if not k else (0,(4,2.4)))
        a.set_xlim(-.30,1)
        a.set_ylim(-.03,1.035)
        a.set_xticks([-.2,0.,.2,.4,.6,.8,1.])
        a.set_yticks([0,.25,.5,.75,1])
        a.set_xlabel(r"Log gravity parameter $\Gamma$",labelpad=10)
        a.tick_params(length=0,pad=5,labelsize=10)
        a.grid(color=pale)
        a.yaxis.set_major_formatter(PercentFormatter(xmax=1))
        gap=next(float(q["cdf_gap"]) for q in cdf if q["variable"]=="gamma_log" and q["sector"]==part)
        a.text(.97,.085,f"Max CDF gap   {gap:.4f}",transform=a.transAxes,color=ink,
               fontsize=11,weight="bold",ha="right",bbox=dict(fc="white",ec="none",pad=3))
    label(.05,.125,"━   Archived draws",12,True,red)
    label(.226,.125,"┅   Integrated model",12,True,te)
    label(.47,.126,"B and C show cumulative posterior probabilities.",12,False,gray)
    label(.05,.052,"Maximum gaps use unbinned samples. Curves use intervals of 0.01. Conditional agreement does not determine the cause of differing weights.",11.3,False,gray)
    fig.savefig(dest,dpi=134,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
