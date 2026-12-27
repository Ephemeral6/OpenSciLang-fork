"""Plot signed monthly means from months.csv. Usage: python figure.py months.csv new.png"""
import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle


def render(source, output):
    with source.open(encoding="utf-8") as f:
        data = {r["month"]: r for r in csv.DictReader(f)}
    fig = plt.figure(figsize=(13.6, 5.8), facecolor="white")
    ink, muted = "#162f41", "#4c6270"
    scale = LinearSegmentedColormap.from_list("wind", ["#184f79", "#7cb4d5", "#f9faf6", "#f5bd76", "#ad4b14"])
    norm = Normalize(-15,15,clip=True)
    fig.text(.038,.902, "The 45 hPa wind reversed two months before the 40 hPa wind in 2019–20", size=18,
             color=ink, weight="bold")
    fig.text(.038,.828,"Singapore Changi    /    Monthly eastward wind (m/s)    /    KIT v30", color=muted, size=12)
    fig.text(.668,.828,"Easterly  (−)", color="#205f8e", size=12, weight="bold")
    fig.text(.826,.828,"Westerly  (+)", color="#aa5015", size=12, weight="bold")
    for x, year in [(.072,2015),(.559,2019)]:
        ax = fig.add_axes([x,.226,.409,.47])
        ax.set_xlim(0,7)
        ax.set_ylim(5,0)
        ax.set_xticks([j+.5 for j in range(7)], ["Oct","Nov","Dec","Jan","Feb","Mar","Apr"])
        ax.set_yticks([i+.5 for i in range(5)], [30,35,40,45,50])
        ax.tick_params(length=0, pad=8, colors=muted, labelsize=11.5)
        for spine in ax.spines.values():
            spine.set_visible(False)
        ax.text(0,1.08, f"{year} – {year+1}", transform=ax.transAxes, size=13.5, color=ink, weight="bold")
        ax.text(-.088,1.08,"hPa",transform=ax.transAxes, size=10, color=muted)
        for j in range(7):
            month = f"{year+(j>=3)}-{(j+9)%12+1:02d}"
            u = [int(data[month][f"U{p}_10"])/10 for p in (30,35,40,45,50)]
            for i, speed in enumerate(u):
                inner = u[0]>0 and u[4]>0 and speed<0
                ax.add_patch(Rectangle((j,i),1,1,fc=scale(norm(speed)),ec="white",lw=2))
                if inner:
                    ax.add_patch(Rectangle((j+.046,i+.062),.908,.876,fc="none",lw=1.7,
                                           ec=ink if abs(speed)<10 else "white"))
                ax.text(j+.5,i+.5,f"{speed:.1f}".replace("-","−"),ha="center",va="center",size=11.5,
                        color="white" if abs(speed)>10 else ink,weight="bold" if inner else "normal")
        ax.axvline(3, color=ink,lw=1.5)
    fig.text(.038,.078,"Outlined cells mark negative winds with positive winds at both 50 and 30 hPa.",size=11.6,color=ink)
    fig.text(.038,.029,"Color saturates at ±15 m/s. Numbers retain the reported precision. The vertical lines separate calendar years.",
             size=10.4,color=muted)
    with output.open("xb") as f:
        fig.savefig(f,format="png",dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    render(*map(Path, sys.argv[1:]))
