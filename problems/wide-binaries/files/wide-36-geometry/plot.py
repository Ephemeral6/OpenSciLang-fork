"""Plot the public-table and projection audit."""
import csv
from pathlib import Path
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def draw(root,output):
    def read(name):
        with (root/(name+".csv")).open(encoding="utf-8") as f:
            return list(csv.DictReader(f))
    a,b=read("match"),read("projection")
    assert [r["id"] for r in a]==[r["id"] for r in b]
    ink,sea,red,grey="#163147","#067767","#B54C2D","#51687C"
    plt.rcParams.update({"font.size":10,"text.color":ink,"xtick.color":grey,
                         "ytick.color":grey,"axes.labelcolor":ink})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(12.2,5.8))
    fig.subplots_adjust(left=.09,right=.96,wspace=.29,bottom=.223,top=.74)
    fig.text(.056,.91,"Two checks on how projected separation enters a 36-binary model",
             size=17,weight="bold")
    fig.text(.056,.844,"Left   /   measurement scale by binary      Right   /   orientation probabilities before any velocity fit",
             color=grey,size=10.5)
    for x in (ax,bx):
        x.grid(axis="y",color="#E6EBEE")
        x.set_axisbelow(True)
        x.tick_params(which="both",length=0,pad=6)
        for sp in x.spines.values():
            sp.set_visible(False)
    xx=np.array([float(row["angle_rad"])*206264.806 for row in a])
    ax.set_title("A    Width relative to separation",loc="left",fontsize=12,weight="bold",pad=13)
    for k,c,label in [("frac_code",red,"Script"),("frac_physical",sea,"Propagated")]:
        ax.scatter(xx,[100*float(r[k]) for r in a],color=c,alpha=.84,s=22)
    ax.axhline(5,color=ink,ls="--",lw=1)
    ax.set(xscale="log",yscale="log",xlabel="Angular separation (arcsec)",ylabel="Relative width (%)",
           xlim=(14,1070),ylim=(.018,3100))
    ax.text(16,24,"Public script",color=red,weight="bold")
    ax.text(16,1.65,"5% floor",color=ink,weight="bold")
    ax.text(360,.4,"Propagated",color=sea,weight="bold",ha="center")
    bx.set_title("B    Projecting back onto a different sky plane",loc="left",fontsize=12,weight="bold",pad=13)
    bx.set(xlim=(-1,91),ylim=(-1,104),xlabel="Absolute declination of star A (degrees)",
           ylabel="Directions missing input by >5% (%)")
    bx.set_xticks(range(0,91,15))
    theta=np.degrees(np.arccos([float(row["sin_axis_angle"]) for row in b]))
    bx.scatter(theta,[float(row["outside_5pct"])*100 for row in b],color=red,s=26,alpha=.85)
    bx.scatter(theta,np.zeros_like(theta),color=sea,s=21,alpha=.75)
    bx.text(4,63,"Different axes   /   mean 83.4%",weight="bold",color=red)
    bx.text(4,8,"Same axis   /   zero without clipping",weight="bold",color=sea,size=9.3)
    fig.text(.056,.059,"Geometric branch of the public Saad & Ting script, revision 4333e9f. The right panel averages over isotropic directions for each star A.",
             fontsize=9.4,color=grey)
    fig.savefig(output,dpi=135)
    plt.close(fig)

if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
