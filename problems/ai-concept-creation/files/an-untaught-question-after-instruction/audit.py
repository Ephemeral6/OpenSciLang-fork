"""Independent check from the supplied tables. No participant program needed."""
import math,json,csv,sys
from pathlib import Path
import numpy as np

sets=["development","202601","202604","202607","202610"]
k=np.arange(-7.,8.)
def load(name):return json.loads(Path(name+".json").read_bytes())
def cases(tag):
    if tag=="development":
        a=np.concatenate([np.genfromtxt(f+".csv",delimiter=",",skip_header=1) for f in ("train","dev1","dev2")])
        x=a[:,:6]
        ok=(a[:,6:].min(1)==1)
        start=960
    else:
        a=np.genfromtxt("epn-"+tag+".csv",delimiter=",",skip_header=1)[480:12000]
        x=a[:,[1,2,3,6,7,8]].astype("f").astype("d")
        ok=(a[:,4]==0)&(a[:,9]==0)&np.isfinite(x).all(1)&(abs(x).max(1)<=1024)
        ok&=(x[:,:3]!=0).any(1)&(x[:,3:]!=0).any(1)
        start=480
    ids=np.where(ok.reshape(-1,15).sum(1)==15)[0]
    clips=x.reshape(-1,15,6)[ids]
    return clips,ids,(start+15*ids+7)%1440

def get_peak(clips,t):
    M=np.c_[np.ones(len(t)),np.cos(t*(math.tau/1440)),np.sin(t*(math.tau/1440))]
    P=clips[:,:,[1,4]].sum(1)/15.
    beta=np.linalg.solve(M.T@M,M.T@P)
    return np.array([math.atan2(s,c)*1440/math.tau%1440 for c,s in zip(beta[1],beta[2])])

def third(b):
    r=np.linalg.norm(np.mean(b,axis=0))
    g=b[1:]-b[:-1]
    x,y,_=g.T
    num=x[:-1]@y[1:]-x[1:]@y[:-1]
    den=.26*(r/1000.)**2+((g[1:]**2).sum()+(g[:-1]**2).sum())
    return 2*num/den

def single(b):
    u=b/np.linalg.norm(b,axis=1)[:,None]
    triples=np.stack([u[:-2],u[1:-1],u[2:]],axis=1)
    g=np.diff(u,axis=0)
    norm2=np.sum(g*g,axis=1)
    return 2.*np.linalg.det(triples).sum()/(.26e-6+norm2[1:].sum()+norm2[:-1].sum())

def controls():
    t=np.arange(15.)*np.pi/2.
    b=np.c_[np.cos(t),np.sin(t),np.ones(15)*5.]
    assert third(b)>.99 and third(b[::-1])<-.99
    assert third(np.ones((15,3)))==0.
    assert abs(single(b)+single(b[::-1]))<1e-12
    x=np.stack([b,b],axis=2).reshape(15,-1)
    return True
def check(tag,fixed):
    b,ids,t=cases(tag)
    record=load("development") if tag=="development" else load("outcome")["monthly"][tag]
    assert len(ids)==record["n"]
    rows=list(csv.DictReader(Path("rows-"+tag+".csv").open("r",encoding="ascii")))
    assert len(rows)==len(ids)*2
    D=ids//96
    # Keep the unused row for a calendar day with no eligible clips.
    peak=np.array([get_peak(b[D!=d],t[D!=d]) for d in range(7 if tag=="development" else 8)])
    assert np.max(abs(peak-record["peaks"]))<1e-8
    gaps=np.zeros(5)
    n0=0
    for j,name in enumerate(["19","18"]):
        info=record["sat"][name]
        tally={m:np.zeros(3,int) for m in ("post","before","fixed","R")}
        pairs=postpairs=0
        for i,(day,minute,slot) in enumerate(zip(D,t,ids,strict=True)):
            row=rows[j*len(ids)+i]
            assert (int(row["sat"]),int(row["slot"]),int(row["day"]),int(row["midpoint"]))==(int(name),slot,day,minute)
            age=(minute-peak[day,j])%1440
            post=age<120
            assert post==bool(int(row["after"]))
            raw=b[i,:,3*j:3*j+3]
            slope=np.linalg.lstsq(np.c_[k,np.ones(15)],raw,rcond=None)[0][0]
            a=raw-np.outer(k,slope)
            for m,cond,v in (("post",post,a),("before",age>=1320,a),("fixed",((minute-fixed[j])%1440)<120,a),("R",post,raw)):
                if cond:
                    norm=np.linalg.norm(v,axis=1)
                    tally[m]+=np.array([1,third(v)<0,third(v/norm[:,None])<0])
            norm=np.sqrt((a*a).sum(1))
            u=a/norm[:,None]
            H=np.column_stack((np.ones(15),u,u*k[:,None]))
            q,r=np.linalg.qr(H,mode="reduced")
            assert int(row["rank"])==7 and np.min(abs(np.diag(r)))>1.e-12
            r2=norm-2*(norm-q@(q.T@norm))
            valid=r2.min()>0
            assert bool(int(row["positive"]))==valid
            a2=r2[:,None]*u if valid else a
            v1,v2=third(a),third(a2)
            assert int(row["negative"])==int(v1<0)
            assert int(row["equal_negative"])==int(third(u)<0)
            if valid:
                assert abs(np.mean(a2*a2)-np.mean(a*a))<1e-6/3
                assert abs(a2.mean(0)-a.mean(0)).max()<1.e-8 and abs(k@(a2-a)).max()/280.<1.e-8
                assert abs(norm.mean()-r2.mean())<1.e-8
                assert np.max(abs(np.linalg.norm(a2,axis=1)-r2))<1e-8
                v=np.linalg.norm(a2,axis=1)
                assert np.max(abs(a2/v[:,None]-u))<1e-9
                assert abs(single(a2)-single(a))<1.e-8
            else:n0+=1
            assert bool(int(row["valid"]))==valid
            flip=valid and v1*v2<0 and min(abs(v1),abs(v2))>1.e-5
            assert flip==bool(int(row["flip"]))
            pairs+=int(flip)
            postpairs+=int(flip and post)
            expected=[float(row[m]) for m in ("omega","other","turn","other_turn","min_r")]
            gaps=np.maximum(gaps,abs(np.array([v1,v2,single(a),single(a2),r2.min()])-expected))
        assert info["all"]["nflip"]==pairs and info["selected"]["nflip"]==postpairs
        for m,v in tally.items():
            assert list(v)==[info[m][p] for p in ("n","negative","equal")]
    assert gaps.max()<1e-7
    return dict(rows=len(rows),nonpositive=n0,max_abs_gaps=gaps.tolist())
if __name__=="__main__":
    assert controls()
    a,i,t=cases("development")
    fixed=get_peak(a[i<288],t[i<288])
    assert np.max(abs(fixed-load("outcome")["fixed"]))<1.e-8
    result={tag:check(tag,fixed) for tag in sets}
    Path("audit.json").write_bytes((json.dumps(result,indent=1)+chr(10)).encode("ascii"))
    print(result)
