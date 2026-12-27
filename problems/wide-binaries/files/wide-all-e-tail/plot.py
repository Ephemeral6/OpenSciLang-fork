"""Plot numerical estimates separately from integer enclosures."""
from pathlib import Path
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def draw(root,png):
    def read(name):
        with (root/(name+".csv")).open(encoding="ascii") as f:
            return list(csv.DictReader(f))
    cert=read("certificate")
    sim=read("simulation")
    ink,sea,orange,gray="#13304B","#047769","#B84D27","#546B7C"
    plt.rcParams.update({"font.size":10,"text.color":ink,"axes.labelcolor":ink,
                         "xtick.color":gray,"ytick.color":gray})
    fig,axes=plt.subplots(1,2,figsize=(12.1,5.6),gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.08,right=.964,top=.744,bottom=.208,wspace=.27)
    fig.text(.056,.91,"How often can projected speed exceed 1.2 times circular speed?",size=16,weight="bold")
    fig.text(.056,.847,"Noise-free Kepler orbits   /   random orientation and time   /   semimajor axis uniform in log up to a cap",color=gray,size=10.8)
    a,b=axes
    for ax in axes:
        ax.tick_params(length=0,pad=5)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#E4EAEE")
        ax.set_xlabel("Eccentricity",labelpad=7)
        for side in ax.spines.values():
            side.set_visible(False)
    for s,c in [("0.0",ink),("0.1",sea),("0.3","#859BA7")]:
        rows=[r for r in sim if r["cutoff"]==s]
        a.plot([float(r["eccentricity"]) for r in rows],[100*float(r["probability"]) for r in rows],
               "o-",color=c,label="No effective cap" if s=="0.0" else "s / upper a = "+s,markersize=3.6,lw=1.8)
    a.axhline(1.94,color=orange,ls="--",lw=1.4)
    a.text(.416,2.005,"Uniform upper bound   1.94%",color=orange,weight="bold",size=10)
    a.legend(loc="upper left",frameon=False,bbox_to_anchor=(-.01,.87),fontsize=9)
    a.set(xlim=(.41,1.008),ylim=(-.025,2.17),ylabel="Tail probability (%)")
    a.set_title("A    Numerical estimates for three cutoffs",loc="left",fontsize=11.5,weight="bold",pad=11)
    b.set_title("B    Bracket for the largest possible tail",loc="left",fontsize=11.5,weight="bold",pad=11)
    left=[int(r["e_lo"])/419430400 for r in cert]
    right=[int(r["e_hi"])/419430400 for r in cert]
    val=[int(r["upper_ppm"])/10000 for r in cert]
    b.stairs(val,[*left,right[-1]],color=ink,lw=1.1,baseline=None)
    b.axhline(1.94,color=orange,ls="--",lw=1.4)
    b.axhspan(1.898841,1.899108,color=sea,alpha=.4)
    b.axhline(1.89884,color=sea,lw=1.25)
    b.text(.962,1.9423,"Upper limit   1.94%",color=orange,weight="bold",fontsize=9)
    b.text(.962,1.893,"Radial limit   ≈ 1.899%",color=sea,weight="bold",fontsize=9)
    b.set(xlim=(.96,1.001),ylim=(1.884,1.952),ylabel="Probability (%)",xticks=[.96,.97,.98,.99,1.])
    fig.text(.057,.057,"The staircase shows upper bounds on eccentricity intervals, not a fit. The radial limit is approached as e tends to 1 from below.",
             color=gray,size=9.6)
    fig.savefig(png,dpi=145)
    plt.close(fig)

if __name__=="__main__":
    draw(*map(Path,sys.argv[1:]))
