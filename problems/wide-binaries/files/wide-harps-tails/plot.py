"""Visual comparison and storage-index influence, using only derived tables."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from states import rows


def plot(src,dest):
    ink="#153453"
    gray="#4b667f"
    teal="#00786d"
    gold="#bc4916"
    mauve="#7e559a"
    line="#d5e2ea"
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"text.color":ink,
                         "axes.labelcolor":ink,"axes.spines.top":False,"axes.spines.right":False,
                         "xtick.color":gray,"ytick.color":gray,"axes.edgecolor":line})
    fig=plt.figure(figsize=(13.6,10.1))
    txt=lambda x,y,t,n=11,c=ink,b=False:fig.text(x,y,t,fontsize=n,color=c,
                                         fontweight="bold" if b else "normal")
    txt(.045,.937,"Two differences in the HARPS pilot archive",22,b=True)
    txt(.045,.892,"Orbital angle restrictions closely track pair 17. The sparse tail of pair 22 remains unexplained.",
        13,gray)
    txt(.045,.811,"A    Pair 17   /   Cumulative distribution",14,b=True)
    txt(.535,.811,"B    Pair 22   /   Upper tail",14,b=True)
    txt(.045,.44,"C    Concentration of nonnegative draws",14,b=True)
    txt(.535,.44,"D    Omit columns from one pair",14,b=True)
    curves=rows(src/"curves.csv")
    colors={"full":teal,"geometry":mauve,"archive":gold}
    styles={"full":"-","geometry":"--","archive":(0,(1,1.3))}
    captions={"full":"Full integral","geometry":"Restricted integral","archive":"Archive"}
    def frame(coord):
        a=fig.add_axes(coord)
        a.grid(axis="y",color=line,lw=.75)
        a.set_axisbelow(True)
        return a
    for i,x in ((17,.105),(22,.596)):
        a=frame([x,.575,.36,.202])
        filtered=[r for r in curves if int(r["pilot"])==i]
        t=np.array([float(q["Gamma"]) for q in filtered])
        for key in colors:
            y=np.array([float(q[key]) for q in filtered])
            a.plot(t,100*(y if i==17 else 1.-y),lw=2.8 if key=="archive" else 2.,
                   color=colors[key],linestyle=styles[key],label=captions[key])
        a.axvline(0.,color=gray,ls=":",lw=.85)
        a.set_xlabel("Log gravity parameter Γ")
        if i==17:
            a.set_xlim(-.30,.40)
            a.set_ylim(-1,101)
            a.set_ylabel("Mass at or below Γ  (%)")
            a.legend(loc="lower right",fontsize=10,frameon=False)
        else:
            a.set_xlim(-.05,.12)
            a.set_ylabel("Mass above Γ  (%)")
            a.set_ylim(-.03,1.58)
            a.set_yticks([0,.3,.6,.9,1.2,1.5])
            a.annotate("Archive",xy=(.011,.05),xytext=(.048,.23),
                       arrowprops=dict(arrowstyle="-",color=gold),color=gold,fontsize=10)
    c=frame([.105,.194,.36,.204])
    counts=rows(src/"columns.csv")
    for i,col,style in [(17,teal,"-"),(22,gold,"--")]:
        y=sorted((int(v["count"]) for v in counts if int(v["pilot"])==i and float(v["threshold"])==0),
                 reverse=True)
        c.plot(np.arange(1,201),100*np.cumsum(y)/sum(y),lw=2,ls=style,color=col,label=f"Pair {i}")
    c.set_xscale("log")
    c.set_xticks([1,2,5,10,20,50,100,200],labels=["1","2","5","10","20","50","100","200"])
    c.set_xlim(1,200)
    c.set_ylim(-1,104)
    c.set_xlabel("Columns included, highest count first")
    c.set_ylabel("Share of draws with Γ ≥ 0  (%)")
    c.legend(loc="center left",frameon=False)
    d=frame([.596,.194,.36,.204])
    cases=rows(src/"leverage.csv")
    for i,col,sym,pos in [(17,teal,"o",-.06),(22,gold,"D",.06)]:
        values=[r for r in cases if int(r["pilot"])==i and int(r["replace_other"])==0 and
                float(r["width"])==.0025]
        x=np.arange(3)+pos
        for j,r in enumerate(values):
            z=float(r["median"])
            d.plot([x[j]]*2,[float(r["q16"]),float(r["q84"])],color=col,lw=2)
            d.scatter(x[j],z,marker=sym,color=col,s=45,label=f"Pair {i}" if j==0 else None,zorder=3)
    d.set_xlim(-.4,2.4)
    d.set_ylim(-.056,.016)
    d.set_xticks([0,1,2],labels=["None","Top one","Top two"])
    d.set_xlabel("Columns omitted by nonnegative count")
    d.set_ylabel("High-group Γ")
    d.legend(fontsize=10,ncol=2,loc="lower left",frameon=False,handlelength=.7,columnspacing=1.1)
    txt(.045,.087,"A–B   Restrictions use inclination, depth, projection and angles. In A the restricted and archived curves nearly coincide.",11,gray)
    txt(.045,.049,"C–D   Columns follow array order reshaped to 200 columns. Points and lines show group medians and 16th to 84th percentiles.",11,gray)
    fig.savefig(dest,dpi=140)
    plt.close(fig)


if __name__=="__main__":
    plot(*map(Path,sys.argv[1:]))
