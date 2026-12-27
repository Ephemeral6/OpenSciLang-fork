"""Draw the Singapore calendar and aggregate estimates. Usage: python plot.py <tables> <new.png>"""
import csv
from pathlib import Path
from statistics import fmean
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Patch


def read(folder, name):
    with (folder/name).open(encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if r["site"]=="SNM00048698"
                and r.get("month","2019-11")=="2019-11"]


def plot(folder, file):
    d = read(folder,"november.csv")
    row, = read(folder,"profiles.csv")
    daily = [[float(r["available45"]) for r in d if r["date"].endswith(f"-{i:02d}")
              and r["complete"]=="1"] for i in range(1,31)]
    teal, gold, ink, slate = "#007272", "#c06422", "#182e41", "#4c6172"
    fig = plt.figure(figsize=(14.1,6.35),facecolor="white")
    fig.text(.043,.902,"Keeping only complete days flips the November 2019 wind estimate",
             fontsize=18.5, color=ink,weight="bold")
    fig.text(.043,.835,"Singapore Changi   /   45 hPa eastward wind in m/s   /   IGRA v2.2   /   00 and 12 UTC",
             color=slate,fontsize=12)
    ax = fig.add_axes([.08,.247,.47,.47])
    ax.bar(range(1,31),[fmean(v) for v in daily],width=.82,
           color=[teal if len(v)==2 else gold for v in daily],zorder=3)
    ax.set(xlim=(.2,30.8),ylim=(-12,10),xticks=[1,5,10,15,20,25,30],
           yticks=[-10,-5,0,5,10])
    ax.grid(axis="y",zorder=0,color="#e0e6ea",linewidth=.8)
    ax.axhline(0,color=ink,zorder=4,lw=1)
    ax.set_xlabel("Day of November",fontsize=12,color=slate,labelpad=7)
    ax.set_ylabel("Daily mean (m/s)",fontsize=12,color=slate,labelpad=4)
    ax.legend(handles=[Patch(fc=teal,label="Both times valid  (16 days)"),
                       Patch(fc=gold,label="One time valid  (14 days)")],
              ncol=2,loc="lower left",bbox_to_anchor=(-.01,1.04),borderpad=0,frameon=False,
              fontsize=11.2,labelcolor=ink,handlelength=1.2,columnspacing=1.6)
    right = fig.add_axes([.707,.247,.258,.47])
    lines = [("All days",float(row["u45"]),ink),
             ("Both times",float(row["paired_45"]),teal),
             ("One time",fmean(v[0] for v in daily if len(v)==1),gold),
             ("00 UTC alone",float(row["utc00_45"]),slate),
             ("12 UTC alone",float(row["utc12_45"]),slate),
             ("Linear in p",float(row["linear45"]),slate)]
    right.set(xlim=(-3.65,1.55),ylim=(-.65,5.65),xticks=[-3,-2,-1,0,1],
              yticks=range(6),yticklabels=[lab for lab,_,_ in lines])
    right.invert_yaxis()
    right.axvline(0,color=ink,lw=1)
    right.grid(axis="x",color="#e0e6ea",lw=.8,zorder=0)
    right.set_title("Monthly means by selection",pad=15,fontsize=12,
                    color=ink,loc="left",weight="bold")
    for i,(_,v,col) in enumerate(lines):
        right.plot([0,v],[i,i],lw=2,color=col,zorder=2)
        right.scatter(v,i,s=65,color=col,zorder=3)
        right.text(v+(.16 if v>0 else -.16),i,f"{v:+.2f}".replace("-","−"),
                   va="center",ha="right" if v<0 else "left",
                   color=col,weight="bold",size=11.5)
    right.set_xlabel("Monthly mean (m/s)",fontsize=12,color=slate,labelpad=7)
    for a in (ax,right):
        a.spines[:].set_visible(False)
        a.tick_params(axis="both",length=0,pad=6,colors=slate,labelsize=11.3)
    fig.text(.043,.081,"Negative is easterly. A valid sounding has winds at both 50 and 30 hPa. Days have equal weight.",
             size=11.3,color=ink)
    fig.text(.043,.035,"The primary interpolation uses log pressure. The last row changes only the interpolation, retaining all 30 days.",
             size=10.8,color=slate)
    with file.open("xb") as stream:
        fig.savefig(stream,format="png",dpi=140)
    plt.close(fig)


if __name__=="__main__":
    plot(*map(Path,sys.argv[1:]))
