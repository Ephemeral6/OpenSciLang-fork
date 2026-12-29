"""Independent checks of the side prediction by Z3 and of the controlled input tests."""
import csv,math,json,sys,itertools
from fractions import Fraction
from statistics import fmean
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from build import build

def exact_artifact():
    # Multiply all field readings by two for integer readings.
    d=json.loads(Path("factorial.json").read_bytes())
    checks=[]
    for row in d["observations"].values():
        b=np.asarray(row["block"])
        a=[[int(2*v) for v in v0] for v0 in b]
        assert np.array_equal(b*2,np.array(a))
        def diff(u):
            return [y-x for x,y in zip(u,u[1:])]
        def dot(u,v):
            return sum(x*y for x,y in zip(u,v))
        sig=[]
        for star in (0,1):
            sub=[line[3*star:3*star+3] for line in a]
            edges=[[y-x for x,y in zip(one,two)] for one,two in zip(sub,sub[1:])]
            sig.append(sum(dot(edge,edge) for edge in edges))
        en=[dot(r,r) for r in a]
        north=[r[1]-r[4] for r in a]
        p,q=diff(north),diff(en)
        assert sum(p)==sum(q)==0
        # V uses all 16 rows below. The 15-row subwindow has the same numerator.
        Vpi=Fraction(dot(p,q),2*4*15*1600)
        L=Fraction(sig[0]-sig[1],15*4)
        assert Vpi==Fraction(201*6*(1 if Vpi>0 else -1),15*1600)
        assert abs(L)==Fraction(2,5)
        assert abs(row["LV"][1]*math.pi-float(Vpi))<1.e-12
        assert math.isclose(row["LV"][0],float(L))
        after=a[1:]
        block_answers=[sum(t[1] for t in after),sum(t[4] for t in after),
                       sum(dot(t[:3],t[:3]) for t in after),sum(dot(t[3:],t[3:]) for t in after)]
        x,y=[diff([r[k] for r in after]) for k in (1,4)]
        assert sum(x)==sum(y)==0 and dot(x,y)==dot(x,y[::-1])==0
        checks.append((block_answers,float(L),float(Vpi)))
    assert len({tuple(c[0]) for c in checks})==1
    assert len(set((l>0,v>0) for a,l,v in checks))==4
    return checks

def lv(block):
    a=np.asarray(block)[:,:6]
    d=a[1:]-a[:-1]
    balance=fmean(np.dot(row[:3],row[:3])-np.dot(row[3:],row[3:]) for row in d)
    # Difference of squares identity without subtracting pressure levels.
    inc=(d*(a[1:]+a[:-1])).sum(1)/(1600*math.pi)
    return balance,np.cov(d[:,1]-d[:,4],inc,ddof=0)[0,1]

def effect(x,i,k):
    end=i-6
    while end>=0 and not x[end,6:].all():
        end-=1
    window=x[end-15:end+1]
    if len(window)!=16 or not window[:,6:].all():
        return 0.
    activity,cov=lv(window)
    if activity*cov<=0:
        return 0.
    ed=np.diff(window[:,:6],axis=0)
    H=activity/((ed*ed).sum()/15+.25)
    def state(m):
        b=x[m,:6]
        return [(b[1]-b[4]+2)/22,(np.dot(b,b)/(1600*np.pi)-3.6)/1.375][1-k]
    def ray(m):
        a=(m+210)*math.pi/720
        return [math.cos(a),math.sin(a)][1-k]
    e=wt=0.
    count=0
    for j in range(24):
        t=end-15*j
        if t<14 or not x[t-14:t+1,6:].all():continue
        r=ray(t-7)
        mean=fmean(state(v) for v in range(t-14,t+1))
        e+=(mean-r)*r
        wt+=r*r
        count+=1
    mem=e/(.25*max(count,6)+.75*wt)
    return -.05*H*(state(end)-ray(end)-.5*ray(end)*mem)*[22,1.375][k]

def run(stage,suffix=None):
    assert (stage=="U")==bool(suffix)
    info=exact_artifact()
    x=build(suffix)
    bounds={"dev":(0,8640),"D":(8640,10065),"U":(10320,10620)}[stage]
    data=json.loads(Path("beyond-"+stage+".json").read_bytes())
    with open("beyond-"+stage+".csv",encoding="ascii",newline="") as stream:
        cases={int(r["start"]):r for r in csv.DictReader(stream)}
    expected=[j for j in range(*bounds,15) if x[j:j+15,6:].sum()==30]
    assert sorted(cases)==expected
    largest=0.
    counts={}
    differences=0
    for i,row in cases.items():
        label=row["period"]
        c=counts.setdefault(label,dict(total=0,usable=0,agree=0,correct=0,activity=0,persistence=0,reconstruct=0))
        c["total"]+=1
        _,V=lv(x[i:i+15])
        assert abs(float(row["future"])-V)<1.e-11
        w=x[i:i+15,:6]
        a,b=w[:,1],w[:,4]
        aa=a.mean()+b-b.mean()
        bb=b.mean()+a-a.mean()
        per=(w*w).sum(1)-aa*aa-bb*bb
        ok=(min(per)>=0 and fmean((w[:,:3]**2).sum(1)-aa*aa)>=0 and
            fmean((w[:,3:]**2).sum(1)-bb*bb)>=0 and sum(per)>0)
        assert ok==(row["constructed"]=="True")
        c["reconstruct"]+=int(ok)
        if i>=21 and x[i-21:i-5,6:].sum()==32:
            L,prior=lv(x[i-21:i-5])
            c["usable"]+=1
            c["activity"]+=int(L*V>0)
            c["persistence"]+=int(prior*V>0)
            if prior*L>0:
                c["agree"]+=1
                c["correct"]+=int(prior*V>0)
        if row.get("secondq"):
            for k,col in enumerate(("q","r")):
                actual=float(row["second"+col])-float(row["without"+col])
                target=effect(x,i,k)
                largest=max(largest,abs(target-actual))
                assert abs(target-actual)<1e-10
                differences+=1
    for label,c in counts.items():
        d=data["segments"][label]
        assert c["total"]==d["n"] and c["usable"]==d["signals"]["n"]
        assert c["agree"]==d["same"]["n"] and c["correct"]==d["same"]["L"]
        assert c["activity"]==d["signals"]["L"] and c["persistence"]==d["signals"]["prior"]
        assert c["reconstruct"]==d["constructed"]==d["flips"]
    v=dict(max_diff=largest,effects=differences,summary=counts,exact_tests=len(info))
    Path("proof-"+stage+".json").write_text(json.dumps(v,indent=1,allow_nan=False)+"\n",encoding="ascii")
    print(v)

if __name__=="__main__":run(*sys.argv[1:])
