"""Compare residuals to extracted axes. Keep trace vertices private.
Outputs include aggregate errors and three witness locations only.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
from columns import derivative,load,save


def get(directory,stem,x):
    u,z,b=np.loadtxt(directory/(stem+".csv"),delimiter=",",skiprows=1).T
    idx=np.argmin(abs(u[:,None]-x[None,:]),axis=1)
    assert np.all(np.diff(idx)>0) and max(abs(u-x[idx]))<7.e-6
    assert max(b)==min(b) and .000029<b[0]<.000030
    return u,z,float(b[0]),idx


def hull(u,z,x):
    # Include a bracketing vertex on either side. Even a piecewise-linear
    # segment cut off by the horizontal tolerance then lies in this hull.
    first=max(0,np.searchsorted(u,x-.003)-1)
    last=min(len(u),np.searchsorted(u,x+.003,side="right")+1)
    return min(z[first:last]),max(z[first:last])


def dual(tag,x,r,D,T,u,z,sign,ids=(0,151,755)):
    def triple(a):
        return [F(float(a[i])) for i in ids]
    A,B=triple(D),triple(T)
    M=[A[i-2]*B[i-1]-A[i-1]*B[i-2] for i in range(3)]
    dot=lambda t:sum(a*b for a,b in zip(M,t))
    assert dot(A)==dot(B)==0
    den=sum(map(abs,M))
    assert den>0
    target=[]
    room=[]
    trace=[]
    for i in ids:
        j=np.argmin(abs(u-x[i]))
        e=F(float(z[j]))
        lo,hi=hull(u,z,x[i])
        dev=max(abs(e-F(float(lo))),abs(e-F(float(hi))))
        room.append(dev)
        target.append(F(float(r[i]))-sign*e)
        trace.append((i,e,lo,hi))
    width=F(30,10**6)
    lower=abs(dot(target))/den
    robust=lower-sum(abs(t)*v for t,v in zip(M,room))/den
    # A full vertical line width plus another 10^-6 for coordinate rounding.
    final=robust-width-F(1,10**6)
    out=[]
    for h,(i,e,lo,hi) in enumerate(trace):
        out.append(dict(source=tag,sign=sign,row0=i,y_over_R=x[i],r=r[i],
                        D=D[i],T=T[i],displayed=float(e),low=lo,high=hi,
                        coef=str(M[h]/den),decimal=float(M[h]/den),
                        direct_lower=float(lower),horizontal_lower=float(robust),
                        after_allowance=float(final)))
    assert final>F(1,4000)
    return out


def run(raw,work,out):
    p,b,zz,rz,k,se,sm=load(raw,"5K")
    x=p[:,1]
    r=p[:,0]
    D=-p[:,6]
    T=-b[:,7]
    curves,results,proof,sections=[],[],[],[]
    for name in ("early","trace"):
        u,z,width,ix=get(work,name,x)
        curves.append((u,z,ix))
        for side in (1,-1):
            proof.extend(dual(name,x,r,D,T,u,z,side))
            for col in (7,8,9):
                for s in (1,-1):
                    actual=r-D-s*b[:,col-1]
                    err=actual[ix]-side*z
                    results.append(dict(source=name,sign=side,stress_column=col,multiplier=s,
                                        count=len(ix),line_width=width,
                                        max_x_gap=max(abs(x[ix]-u)),
                                        figure_min=min(z),figure_max=max(z),
                                        data_min=min(actual),data_max=max(actual),
                                        mae=np.mean(abs(err)),rmse=np.sqrt(np.mean(err**2)),
                                        max_abs=max(abs(err)),within=int((abs(err)<=width).sum())))
        for label,d in (("reported",D),("five",derivative(p[:,2],p[:,5],5)),
                        ("seven",derivative(p[:,2],p[:,5],7))):
            delta=r[ix]-d[ix]-T[ix]-z
            for j in range(10):
                a=(u>=j/10)&(u<(j+1)/10)
                sections.append(dict(source=name,derivative=label,start=j/10,count=int(a.sum()),
                                     average=delta[a].mean(),mae=np.mean(abs(delta[a])),
                                     max_abs=max(abs(delta[a]))))
    (u,z,idx),(v,t,j)=curves
    assert np.array_equal(idx,np.arange(len(x)))
    same=dict(vertices=len(j),omitted=len(idx)-len(j),max_x=max(abs(u[j]-v)),max_y=max(abs(z[j]-t)))
    save(out,"versions",[same])
    save(out,"residuals",results)
    save(out,"witness",proof)
    save(out,"bands",sections)
    print("editions",same)
    for name in ("early","trace"):
        a=sorted([x for x in results if x["source"]==name],key=lambda t:t["mae"])
        assert (a[0]["sign"],a[0]["stress_column"],a[0]["multiplier"])==(1,8,-1)
        print(name,"best",a[0],"second MAE",a[1]["mae"])
        print("lower bounds",[(q["sign"],q["after_allowance"]) for q in proof
                                if q["source"]==name and q["row0"]==0])


if __name__=="__main__":
    run(*[Path(x) for x in sys.argv[1:4]])
