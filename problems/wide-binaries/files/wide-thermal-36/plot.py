"""Record figure. Only the displayed window is clipped, never the fitted densities."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from orbit_data import MEMBERS,rows


def main(src,out):
    table=rows(src/"table2.csv")
    grid=rows(src/"density.csv")
    selected={int(t["id"]) for t in rows(MEMBERS/"membership.csv") if t["v5"]=="1"}
    ids=np.array([int(t["id"]) for t in table])
    keep=np.isin(ids,list(selected))
    inferred=np.array([float(t["inferred"]) for t in table])
    orig=inferred-np.array([float(t["difference"]) for t in table])
    g=np.array([float(t["Gamma"]) for t in grid])
    ink="#15334f"
    teal="#007a68"
    orange="#bb441b"
    purple="#7751a0"
    light="#d9e3e9"
    muted="#506679"
    plt.rcParams.update({"font.family":"DejaVu Sans","axes.spines.top":False,"axes.spines.right":False,
                         "font.size":11.5,"text.color":ink,"axes.labelcolor":ink,"axes.edgecolor":light,
                         "xtick.color":muted,"ytick.color":muted})
    fig=plt.figure(figsize=(13.4,7.5),facecolor="white")
    def label(x,y,s,size=12,bold=False,c=ink):
        fig.text(x,y,s,fontsize=size,fontweight="bold" if bold else "normal",color=c)
    label(.06,.924,"How much does the list of wide binaries matter?",21,True)
    label(.06,.863,"One thermal orbit model and one corrected input table throughout. The inferred scale depends on membership.",12,False,muted)
    label(.06,.778,"A    Combined gravity distributions",14,True)
    label(.57,.778,"B    Individual posterior medians",14,True)
    ax=fig.add_axes([.086,.247,.408,.47])
    styles=[("v5","Chae v5  (36)",teal,"-"),("st","ST  (36)",orange,"-"),
            ("common","Intersection  (32)",ink,"--"),("v5_34","v5 without 3 and 59  (34)",purple,"-.")]
    for key,name,color,ls in styles:
        y=np.array([float(t[key]) for t in grid])
        ax.plot(g,y,label=name,c=color,lw=2.5,ls=ls)
        if key in ("st","v5"):
            ax.fill_between(g,0,y,alpha=.08,color=color)
    ax.axvline(0.,ymax=.75,ls=":",color=muted,lw=1.3)
    ax.set_xlim(-.113,.236)
    ax.set_xticks([-.10,-.05,0,.05,.10,.15,.20])
    ax.set_ylim(0,25)
    ax.set_yticks([0,5,10,15])
    ax.grid(axis="y",color=light)
    ax.set_xlabel(r"Log gravity parameter   $\Gamma$",labelpad=9)
    ax.set_ylabel(r"Density per unit $\Gamma$",labelpad=9)
    ax.legend(loc="upper center",frameon=False,ncol=2,fontsize=10.4,columnspacing=1.)
    ax2=fig.add_axes([.605,.247,.33,.47])
    ax2.plot([-1.,1.],[-1.,1.],c=muted,lw=1.1,ls="--",zorder=1)
    for m,label0,col,marker in [(~keep,"Other 39","#9dabb9","o"),(keep,"Chae v5   36",teal,"o")]:
        ax2.scatter(orig[m],inferred[m],s=36,c=col,marker=marker,edgecolor="white",linewidths=.45,
                    label=label0,zorder=3)
    for i,offset in [(53,(13,-3)),(20,(7,-34)),(72,(-40,23))]:
        x,y=orig[i-1],inferred[i-1]
        ax2.scatter([x],[y],s=34,c=orange,marker="D",edgecolor="white",linewidths=.6,zorder=4)
        ax2.annotate(str(i),(x,y),xytext=offset,textcoords="offset points",
                     arrowprops=dict(arrowstyle="-",color=orange,lw=.85),color=orange,weight="bold",
                     fontsize=10.3,zorder=6,bbox=dict(boxstyle="round,pad=.13",fc="white",ec="none"))
    ax2.set(xlim=(-.84,.8),ylim=(-.84,.8))
    ax2.set_xticks([-.6,-.3,0,.3,.6])
    ax2.set_yticks([-.6,-.3,0,.3,.6])
    ax2.set_xlabel(r"Table 2, v5   $\Gamma$",labelpad=9)
    ax2.set_ylabel(r"Reconstructed   $\Gamma$",labelpad=9)
    ax2.grid(color=light,zorder=0)
    ax2.legend(loc="upper left",facecolor="white",framealpha=1.,edgecolor="none",fontsize=10.6)
    label(.06,.093,r"$\Gamma = \log_{10}\sqrt{G/G_{\mathrm{N}}}$       ST = public Saad & Ting list. All curves use the same likelihood.",11.3,False,muted)
    label(.06,.037,"The diagonal marks agreement. Orange diamonds mark selected pairs with large discrepancies.",11.3,False,muted)
    fig.savefig(out,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
