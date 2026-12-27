"""Plot a six-chip support counterexample and pooled bounds."""
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.ticker import PercentFormatter

from tables import read

dark = "#122d45"
muted = "#4a6276"
green = "#007967"
orange = "#bc4b1e"


def example(ax):
    ax.set_xlim(-1.7, 5.75)
    ax.set_ylim(-1.4, 3.05)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.text(-1.5, 3.25, "Can one A supply two positions?", fontsize=13, weight="bold", c=dark)
    for i, (orig, dest) in enumerate(zip("AABABB", "ABBAAB")):
        for y, label in [(1.45,orig), (0,dest)]:
            hilite = (y>0 and i==3) or (y==0 and i in (3,4))
            ax.add_patch(Circle((i,y), .34, facecolor=orange if hilite else "#e9eff5",
                                edgecolor="none", zorder=2))
            ax.text(i,y,label, ha="center",va="center",weight="bold",
                    color="white" if hilite else dark,fontsize=12)
        ax.text(i,2.04,str(i+1),ha="center",color=muted,fontsize=10)
    for y, label in [(1.45, "Original"), (0, "New")]:
        ax.text(-.55,y,label, fontsize=10.5, ha="right", va="center", color=muted)
    for i in [3,4]:
        ax.annotate("",xy=(i,0),xytext=(3,1.45),
                    arrowprops=dict(arrowstyle="-|>",color=orange,lw=1.9,shrinkA=15,shrinkB=15))
    ax.text(-1.5,-.87,"Positions 4 and 5 both need the original A at 4.",
            fontsize=10, color=muted)


def bounds(ax,d):
    rows = read(d,"bounds.csv")
    ax.set_xlim(0,1)
    ax.set_ylim(-.48,1.7)
    ax.set_yticks([])
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.tick_params(axis="x", length=0,pad=6,colors=muted)
    ax.grid(axis="x",color="#e5ebef",lw=1,zorder=0)
    for obj in ax.spines.values():
        obj.set_visible(False)
    ax.text(0,1.87,"Removable share of excess changes", fontsize=13, weight="bold", c=dark)
    ax.axvline(.5, color=muted, lw=1.3, ls="--")
    ax.text(.50,1.56,"50%", ha="center", va="center", fontsize=10,
            color=muted, bbox=dict(fc="white", ec="none", pad=1))
    for y, rule, label, color in [(1,"S1B","Local support",green),(0,"M1B","One-to-one",orange)]:
        arr = [r for r in rows if r["rule"]==rule]
        b, o, l, u = (sum(int(t[k]) for t in arr) for k in ("base","observed","lower","upper"))
        left, right = (o-u)/(o-b), (o-l)/(o-b)
        ax.plot([left,right],[y,y],lw=6,c=color,solid_capstyle="round")
        ax.scatter([left,right],[y,y],s=35,zorder=5,color="white",edgecolor=color,lw=1.8)
        ax.text(.005,y+.23,label,ha="left",fontsize=11,color=dark,weight="bold")
        for x, offset in [(left,-.012),(right,.012)]:
            ax.text(x+offset,y-.28,f"{x:.2%}",ha="center",color=color,weight="bold",fontsize=11)
    ax.set_xlabel("Bounds from feasible charts and integer checks",labelpad=9,fontsize=10,color=muted)


if __name__ == "__main__":
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.0), gridspec_kw={"width_ratios":[1.15, 1]})
    fig.subplots_adjust(left=.03,right=.96,top=.82,bottom=.20,wspace=.14)
    example(axes[0])
    bounds(axes[1],Path(sys.argv[1]))
    fig.savefig(sys.argv[2], dpi=160, metadata={"Software":"Matplotlib"})
