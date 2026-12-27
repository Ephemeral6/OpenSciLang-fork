"""Plot aggregate errors and all hue-offset controls."""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,TwoSlopeNorm
import numpy as np


def draw(root,output):
    def read(name):
        with (root/(name+".csv")).open(encoding="utf-8",newline="") as f:
            return list(csv.DictReader(f))
    ink,sea,red,grey="#163248","#05745F","#B24B32","#526779"
    plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
                         "xtick.color":grey,"ytick.color":grey,"font.family":"DejaVu Sans"})
    fig=plt.figure(figsize=(12,9.25),facecolor="white")
    fig.text(.07,.948,"How much does another region’s naming map help?",fontsize=19,weight="bold")
    fig.text(.07,.912,"World Color Survey    /    79 languages    /    600 chip pairs    /    lower error is better",
             fontsize=11,color=grey)
    fig.text(.07,.851,"A    Mean absolute error",size=12,weight="bold")
    fig.text(.55,.851,"B    Aligned maps give the largest gain",size=12,weight="bold")
    a=fig.add_axes([.073,.60,.366,.224])
    b=fig.add_axes([.575,.60,.375,.224])
    for ax in (a,b):
        for side in ax.spines.values():
            side.set_visible(False)
        ax.tick_params(length=0,pad=5)
        ax.set_axisbelow(True)
    main=read("variants")[0]
    for j,(label,key,color) in enumerate([("Intercept only","constant","#A8B7C0"),
                ("Visual features","visual",ink),("Visual + donor map","augmented",sea),
                ("Donor mean alone","donor","#3F9988")]):
        v=float(main[key])
        a.barh(j,v,height=.25,color=color)
        a.text(0,j-.2,label,va="bottom",size=10)
        a.text(v+.003,j,f"{v:.5f}",va="center",color=ink,size=10)
    a.set(xlim=(0,.19),ylim=(3.5,-.7),xticks=[0,.05,.10,.15],yticks=[])
    a.grid(axis="x",color="#EBEFF2")
    r=read("rotations")
    offsets=list(range(-19,21))
    for area in ["AF","AP","NC","SA"]:
        b.plot(offsets,[float(r[k%40][area])*100 for k in offsets],color="#B7C5CD",lw=1.35)
    diff=[float(r[k%40]["gain"])*100 for k in offsets]
    b.axhline(0,color=grey,lw=.7)
    b.plot(offsets,diff,color=sea,lw=2.3)
    b.scatter(0,diff[19],color=sea,s=42,zorder=4)
    b.text(1.2,2.14,"+2.20",color=sea,weight="bold")
    b.set(xticks=[-15,-10,-5,0,5,10,15,20],xlim=(-19,20),ylim=(-.5,2.65),yticks=[0,1,2])
    b.grid(axis="y",color="#EBEFF2")
    b.text(-18.6,2.27,"By target region",color=grey,size=9.4)
    b.text(-18.6,1.9,"All languages",color=sea,size=9.4,weight="bold")
    b.set_xlabel("Donor hue offset in columns",labelpad=5)
    b.set_ylabel("Error reduction × 100",labelpad=5)
    fig.text(.07,.486,"C    Where the visual model improves or gets worse after adding the donor map",
             size=12,weight="bold")
    edges=read("edges")
    cmap=LinearSegmentedColormap.from_list("benefit",[red,"#F7F7F3",sea])
    norm=TwoSlopeNorm(vmin=-3.2,vcenter=0,vmax=8)
    for letter,y,h in [("H",.288,.162),("V",.118,.142)]:
        ax=fig.add_axes([.09,y,.855,h])
        z=np.array([100*float(r["gain"]) for r in edges if r["direction"]==letter]).reshape(-1,40)
        im=ax.imshow(z,cmap=cmap,norm=norm,aspect="auto",interpolation="nearest")
        labels=list("BCDEFGHI") if letter=="H" else [a+"–"+b for a,b in zip("BCDEFGH","CDEFGHI")]
        ax.set_yticks(range(len(labels)),labels,fontsize=9)
        ax.set_xticks(range(40),range(1,41),fontsize=9)
        ax.tick_params(length=0,pad=4,labelbottom=letter=="V")
        for side in ax.spines.values():
            side.set_visible(False)
        ax.set_xticks(np.arange(40)-.5,minor=True)
        ax.set_yticks(np.arange(len(labels))-.5,minor=True)
        ax.tick_params(which="minor",length=0)
        ax.grid(which="minor",color="white",lw=.7)
    fig.text(.09,.052,"Top  /  to the next hue column, wrapping 40 to 1",fontsize=9.6,color=grey)
    fig.text(.09,.027,"Bottom  /  to the next row in the same column",fontsize=9.6,color=grey)
    cb=fig.colorbar(im,cax=fig.add_axes([.55,.045,.397,.016]),orientation="horizontal",
                    ticks=[-3,-2,-1,0,2,4,6,8],extend="max")
    cb.ax.tick_params(length=0,pad=4,labelsize=8)
    cb.outline.set_visible(False)
    fig.text(.55,.071,"Worse",color=red,fontsize=9,weight="bold")
    fig.text(.75,.071,"Error reduction × 100",color=grey,fontsize=9,ha="center")
    fig.text(.947,.071,"Better",color=sea,fontsize=9,ha="right",weight="bold")
    fig.savefig(output,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
