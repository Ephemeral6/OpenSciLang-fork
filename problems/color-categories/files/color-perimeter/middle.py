"""Post hoc. Keep scoring rectangles fixed and change only training rows."""
from pathlib import Path
import sys
import numpy as np
from frame import (prepare,AREAS,sources,save,averaged,Board,donor_groups,
                   maps,score)
from study import matrix_group


def middle_folds(board,top,bottom):
    # 0: BCD, 1: CDE, ..., 5: GHI. Score starts 1..4 in every design.
    allowed=np.isin(board.row,np.arange(1-top,5+bottom))
    interior=(board.row>0)&(board.row<5)
    splits=[]
    for tr,te in board.blocks():
        test=te[interior[te]]
        train=tr[allowed[tr]]
        assert len(train)==32*(4+top+bottom) and len(test)==16
        assert not set(board.chips[train].ravel())&set(board.chips[test].ravel())
        # The moment scorer needs each output row filled. Predict all rows,
        # then select only the fixed middle test rows for the comparison.
        splits.append((train,te))
    return splits,interior


def interpret(target,matrix,board,V,src,top,bottom):
    folds,mask=middle_folds(board,top,bottom)
    data=board.inputs(V,src)
    F,P=board.design(data)
    A,B=[list(maps(x,folds)) for x in (F,P)]
    def error(op,m,t=2):
        return score(op,matrix,m,t)[mask].mean()
    gains=[error(A,k)-error(B,k) for k in range(2,9)]
    # Quadratic after multiplication by m(m-1). Infer coefficients using
    # the smallest training sizes and test the rest independently.
    Z=np.array([[1,1/k,1/(k*(k-1))] for k in range(2,9)])
    coeff=np.linalg.solve(Z[:3],gains[:3])
    np.testing.assert_allclose(Z@coeff,gains,rtol=0,atol=1.e-14)
    f=error(A,5,5)
    p=error(B,5,5)
    assert abs((f-p)-gains[3])<1.e-14
    return dict(region=target,include_B=top,include_I=bottom,base=f,plus=p,gain=f-p,
                a=coeff[0],b=coeff[1],c=coeff[2],
                **{"m"+str(i):val for i,val in enumerate(gains,2)})


def average(rows,weights):
    return {k:np.average([r[k] for r in rows],weights=weights) for k in rows[0]
            if k not in ("region","include_B","include_I")}


def run(files,out):
    people,V=prepare(*files)
    groups=donor_groups(people)
    G=Board()
    moments=matrix_group(G,people)
    rows=[]
    weights=[len(groups[g]) for g in AREAS]
    for top,bottom in ((0,0),(1,0),(0,1),(1,1)):
        subset=[interpret(g,moments[g],G,V,sources(people,g),top,bottom) for g in AREAS]
        total=average(subset,weights)
        print("middle",top,bottom,total,flush=True)
        rows.extend(subset)
        rows.append(dict(region="all",include_B=top,include_I=bottom,**total))
    save(out,"interior",rows)
    cropped=Board(inside=True)
    idx=(G.row>0)&(G.row<5)
    assert np.array_equal(G.W[idx],cropped.W)
    # The direct predictor needs no target training. Compare all rotations.
    shifts=[]
    for kind,mask in [("whole",np.ones(G.size,dtype=bool)),("middle",idx)]:
        obs=[]
        fixed=[]
        cost=[]
        for g,group in groups.items():
            z=G.inputs(V,sources(people,g))[-1]
            signal=np.stack([G.W @ q.J for q in group])
            test=averaged(moments[g],5).diagonal()
            cost.extend([test[mask].mean()]*len(group))
            obs.extend(signal[:,mask])
            fixed.extend([z[mask]]*len(group))
        obs=np.array(obs)
        fixed=np.array(fixed)
        baseline=np.mean(cost)
        choices=[]
        for s in range(40):
            val=np.roll(fixed.reshape(len(obs),-1,40),s,axis=-1).reshape(fixed.shape)
            gain=(2*val*obs-val**2).mean(axis=1)
            choices.append(gain.mean())
            shifts.append(dict(set=kind,shift=s,zero=baseline,
                               direct=baseline-gain.mean(),gain=gain.mean(),
                               better=int(sum(gain>1.e-12))))
        print(kind,baseline,choices[0],max(choices[1:]))
    save(out,"direct",shifts)


if __name__=="__main__":
    run([Path(p) for p in sys.argv[1:4]],Path(sys.argv[4]))
