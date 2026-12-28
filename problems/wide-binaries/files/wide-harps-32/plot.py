"""Compare group intervals and two single-curve replacements."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pilot32 import rows


def main(src,path):
    ink="#163450"
    gray="#50677c"
    light="#d9e5ed"
    model="#007669"
    arc="#bd4413"
    violet="#7c509c"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11.5,"text.color":ink,
                         "axes.labelcolor":ink,"axes.spines.top":False,"axes.spines.right":False,
                         "xtick.color":gray,"ytick.color":gray,"axes.edgecolor":light})
    fig=plt.figure(figsize=(14,7.6),facecolor="white")
    def label(x,y,t,size=12,col=ink,bold=False):
        fig.text(x,y,t,fontsize=size,color=col,weight="bold" if bold else "normal")
    label(.042,.92,"Two ways to combine the same 32 HARPS binaries",22,bold=True)
    label(.042,.858,"Archived draws and independent thermal-orbit integration at fixed group membership",13,gray)
    label(.042,.765,"A   Combined intervals",14,bold=True)
    label(.56,.765,"B   Replacing two high-group curves",14,bold=True)
    stats={t["group"]:t for t in rows(src/"summary.csv")}
    a=fig.add_axes([.159,.253,.34,.435])
    groups=[("low","Low  (8)"),("low_no24","Low without 24  (7)"),
            ("low_no1","Low without 1  (7)"),("low_no1_24","Low without both  (6)"),
            ("high","High  (24)")]
    for tag,style,color,o,legend in [("archive","D",arc,-.15,"Archived"),("integral","o",model,.15,"Integrated")]:
        for i,(key,title) in enumerate(groups):
            u,m,v=[float(stats[key][tag+k]) for k in ("16","50","84")]
            a.plot([u,v],[i+o]*2,color=color,lw=2.4,solid_capstyle="round")
            a.scatter(m,i+o,s=57,c=color,marker=style,zorder=3,label=legend if i==0 else None)
    a.axvline(0,c=gray,ls="--",lw=1.1)
    a.set_xlim(-.056,.201)
    a.set_ylim(4.57,-.65)
    a.set_xticks([-.05,0,.05,.10,.15,.2])
    a.set_yticks(range(len(groups)),[t[1] for t in groups],fontsize=10.8)
    a.tick_params(length=0,pad=6)
    a.set_xlabel(r"Log gravity parameter $\Gamma$",labelpad=11)
    a.spines["left"].set_visible(False)
    for y in np.arange(.5,4.5):
        a.axhline(y,c=light,lw=.95,zorder=0)
    a.legend(loc="lower right",frameon=False,fontsize=10.6)
    b=fig.add_axes([.606,.253,.347,.435])
    def xy(items,field):
        return [np.array([float(t[k]) for t in items]) for k in ("Gamma",field)]
    subset=rows(src/"high_curves.csv")
    for series,c,ls,title in [("archive",arc,"-","Archived"),("only17","#8566aa","--","Replace 17"),
                              ("only22","#be8423","-.","Replace 22"),("both",ink,":","Replace both"),
                              ("high",model,"-","Integrated")]:
        x,y=xy(subset if series!="high" else rows(src/"combined.csv"),series)
        b.plot(x,y,c=c,ls=ls,lw=2.3 if series!="both" else 3.,label=title)
    b.set_xlim(-.10,.163)
    b.set_ylim(bottom=0)
    b.axvline(0,c=gray,ls="--",lw=1.,zorder=0)
    b.set_xlabel(r"Log gravity parameter $\Gamma$",labelpad=11)
    b.set_ylabel("Posterior density",labelpad=10)
    b.tick_params(length=0,pad=6)
    b.legend(loc="upper right",frameon=False,fontsize=10.3)
    b.grid(axis="y",color=light,lw=.7)
    label(.042,.104,"A    Markers show medians and lines span the 16th to 84th percentiles. Pair numbers refer to the pilot study.",11.6,gray)
    label(.042,.047,"B    Replacements use the integrated density for the indicated pair, keeping every other archived curve fixed.",11.6,gray)
    fig.savefig(path,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
