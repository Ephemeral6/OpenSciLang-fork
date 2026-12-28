"""Exploratory contrasts across nested filters, plus a fixed-shape check."""
from pathlib import Path
import sys
import numpy as np
from archive import CASES, save
from model import inputs, predict, score, LENGTHS, MODELS


def main(cache,out,parts=None):
    rows, shape, cells = [], [], []
    for case in CASES:
        t,y,E,U,re,rad,V,D = inputs(case,cache,parts)
        for power in (2,4,8):
            W,B,_ = predict(t,y,E,U,LENGTHS,re,power)
            for K in ([4,8,16] if parts else [4]):
                for tag, F in (("level",np.eye(6)),("adjacent",np.diff(np.eye(6),axis=0)),
                               ("center", np.eye(6)-np.ones((6,6))/6),
                               ("short",np.eye(6)[:3]), ("long",np.eye(6)[3:])):
                    v = V[:K]
                    s = F @ W
                    coeff = {k:F @ x for k,x in B.items()}
                    b, err, v2 = score(v,D[:,:K],s,coeff)
                    den = err["zero"].sum()
                    values = {m:err[m].sum()/den for m in MODELS}
                    loss = np.sum(abs(s @ D[:,:K] - b["full"][:,None]*v)**2)
                    assert abs(values["full"]-loss/den) < 1e-10
                    key = dict(case=case, r=power, K=K, metric=tag)
                    rows.append(dict(**key,zero_power=den,**values))
                    # The score as a function of dilation multiplier g is quadratic.
                    scale = b["full"]-b["height"]
                    A = v2*(scale@scale)/den
                    linear = 2*v2*scale@(b["height"]-b["oracle"])/den
                    assert abs(A+linear+values["height"]-values["full"]) < 1e-10
                    assert abs(A-linear+values["height"]-values["reverse"]) < 1e-10
                    if power == 4 and K == 4:
                        shape.append(dict(**key, curvature=A, linear=linear, constant=values["height"],
                                          optimum=-linear/(2*A)))
                        for j in range(len(s)):
                            cells.append(dict(**key, index=j,
                                             **{"b_"+m:b[m][j] for m in MODELS},
                                             **{"rss_"+m:err[m][j] for m in MODELS}))
    save(out/"contrasts.csv",rows)
    save(out/"quadratic.csv",shape)
    save(out/"cells.csv",cells)
    aggregate = []
    for tag in ("level","adjacent","center","short","long"):
        fit = [x for x in shape if x["metric"]==tag]
        a,b,c = [np.mean([x[z] for x in fit]) for z in ("curvature","linear","constant")]
        print(tag,"global optimum",round(-b/(2*a),4),"within cases",[round(x["optimum"],3) for x in fit])
        for hold in "X"+CASES:
            train = [x for x in fit if x["case"]!=hold]
            test = [x for x in fit if x["case"]==hold or hold=="X"]
            coef = -sum(x["linear"] for x in train)/(2*sum(x["curvature"] for x in train))
            scores = {}
            for label,scale in (("height",0.),("full",1.),("reverse",-1.),("fitted",coef)):
                scores[label] = np.mean([x["curvature"]*scale**2+x["linear"]*scale+x["constant"]
                                         for x in test])
            aggregate.append(dict(metric=tag,omit=hold,dilation=coef,**scores))
        items = [r for r in rows if r["metric"]==tag and r["r"]==4 and r["K"]==4]
        print("means",*[round(np.mean([r[m] for r in items]),6) for m in MODELS])
    save(out/"dilation.csv",aggregate)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
