"""Test the six first-round empirical claims alongside the host's preregistered score.
Consult the stage-1 claim and note texts in notes.json. These are not the final programs.
Inspect submissions before calling. Only code matching reviewed.json is loaded."""
import csv, json, sys
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from trial import STAGES, load, build, Panel, predict
from build import starts
W=np.pi/720.

def Z1(ns,h,m,k):
    u,v=ns["_coordinates"](h,k)
    j=np.flatnonzero(h[:,6:].all(axis=1))[::-1]
    l=j[0]-j
    fresh=l<5
    age=.3*l[fresh].mean()
    z=.7*u[j[0]]+.3*u[j[fresh]].mean()
    ix=j[l<180]
    s=ns["_paired"](u[ix],v[ix],j[0]-ix,age)
    a,b=ns["_temporal"](u,j,l,age,z)
    t=.55*a+.4*b
    speed=np.array([s,t,-s,0,abs(t)*np.sign(s),abs(s)*np.sign(t)])
    p=ns["_advance"](h,m,k,u,j,l,age,z,speed)
    theta=(min(90.,13+len(h)-1-j[0])+age)*W
    raw=z*np.cos(theta)+speed[:2]*np.sin(theta)
    out=raw+90 if not k else (raw+2)*200
    return dict(check_main=p[0],check_alt=p[1],reverse=p[2],zero=p[3],sign=p[4],size=p[5],
                plain=out[0],plain_alt=out[1],meta_speed=abs(s))

def Z2(ns,h,m,k):
    z=h[-61:]
    bad=np.flatnonzero(~z[:,6:].all(axis=1))
    b=z[bad[-1]+1:] if len(bad) else z
    end=m(np.tile(z[-1,:6],(15,1)))
    names=("check_main","reverse","fixed_speed","swap_decay","separate")
    if not len(b):return dict.fromkeys(names,end)
    values=ns["_coordinates"](b[:,:6])
    point=values[-1]
    u,w,v=[ns["_ray"](len(h)-1+lag) for lag in (0,360,13)]
    f,g=1.-np.exp(-13/np.array([600.,150.]))
    r=point@u
    s=point@w
    turn=(v-u)*np.clip(r,0,45)
    pull=f*(r-18)*v+g*s*w
    moves=(turn-pull,-turn-pull,18*(v-u)-pull,turn-g*(r-18)*v-f*s*w,
           18*(v-u)-(point-18*u)*np.array([f,g]))
    local,weight,_=ns["_local"](values[:,k],k)
    return {n:ns["_convert"](end,point[k],local+(1.-weight)*shift[k],k) for n,shift in zip(names,moves)}

def Z3(ns,h,m,k):
    ok=h[-1,6:].all()
    p=h[-1,1]-h[-1,4]
    r=np.sum(h[-1,:6]**2)/(1600*np.pi)
    return dict(meta_direction=(p+2 if k else 3.6-r) if ok else None,
                meta_reference=r if k else p)

def Z4(ns,h,m,k):
    z=ns["_local"](h,m)
    tangent,state=ns["_cycle"](h,k)
    v=np.array([1.,0.])+.75*z[4]*state
    blocks=h[len(h)%15:].reshape(-1,15,8)
    valid=blocks[:,:,6:].all(axis=(1,2))
    y=np.array([m(row[:,:6]) for row in blocks[valid]])
    t=15*W*np.arange(1-len(blocks),1)[valid]
    a=np.column_stack([np.ones(len(t)),np.cos(t),np.sin(t)])
    coeff=np.linalg.solve(a.T@a+1.e-8*np.eye(3),a.T@y)[1:]
    c,s=np.cos(13.5*W),np.sin(13.5*W)
    empirical=13*W*np.array([[-s,c],[-c,-s]])@coeff
    f=lambda v:ns["_adjust"](z,.85*v)
    return dict(check_main=f(v@tangent),free=f(v@empirical),shifted6=f(v[0]*tangent[1]-v[1]*tangent[0]),
                meta_steep=float(abs(tangent[0])>np.linalg.norm(tangent)/np.sqrt(2)))

def Z5(ns,h,m,k):
    y=m(np.tile(h[-1,:6],(15,1)))
    local=ns["_local"](h,m,k,h[:,6:].all(axis=1),y)
    c=ns["_daily"](h,m)
    step=(ns["_basis"]([len(h)+12])-ns["_basis"]([len(h)-1]))[0]@c
    return dict(daily=local+.9*step)

def harmonic(h,k,star):
    n=len(h)
    seq=h[:,[1,4][star]] if k==0 else np.sum(h[:,3*star:3*star+3]**2,axis=1)/(800*np.pi)
    ix=np.arange(n-15,n-4321,-15)
    good=h[n-4320:,6+star].reshape(-1,15).all(axis=1)[::-1]
    u=seq[n-4320:].reshape(-1,15).mean(1)[::-1]
    s=ix+7-(n-1)
    a=np.column_stack([np.ones(len(ix)),np.cos(W*s),np.sin(W*s)])
    fits=[]
    for length in (1440,4320):
        take=good&(s>=-length)
        if take.sum()>=72:
            fits.append(np.linalg.lstsq(a[take],u[take],rcond=None)[0][1:])
    return np.mean(fits,axis=0) if fits else None

def Z6(ns,h,m,k):
    val,short,daily,trend=ns["_parts"](h,m,k)
    out=dict(check_main=val+short+daily,check_alt=val+short+trend,last_valid=val,
             no_drift=val+short,reverse=val+short-daily,meta_opposite=float(daily*trend<0),borrow_phase=None)
    if h[-1,6:].all():
        a=harmonic(h,k,k)
        b=harmonic(h,k,1-k)
        if a is not None and b is not None and min(np.linalg.norm(a),np.linalg.norm(b))>0.:
            theta=W*np.arange(6,21)
            step=.65*np.array([np.cos(theta).mean()-1,np.sin(theta).mean()])
            np.testing.assert_allclose(a@step,daily,atol=1.e-9)
            out["borrow_phase"]=val+short+(b@step)*np.linalg.norm(a)/np.linalg.norm(b)
    return out

def compute(stage,suffix=None):
    assert stage in ("dev","D","U") and (stage=="U")==bool(suffix)
    x=build(suffix)
    if stage=="dev":x=x[:8640]
    rows={}
    for f in (Z1,Z2,Z3,Z4,Z5,Z6):
        z=f.__name__
        program=load(z+"_m1","predict")
        print("first",stage,z,flush=True)
        for k,key in enumerate(("q","r")):
            item=z+"_"+key
            m=load(item,"measure")
            p=Panel(x,m)
            for label in ([1,2] if stage=="dev" else [stage]):
                for i in p.points(label):
                    h=x[:i-5].copy()
                    h.flags.writeable=False
                    main,alt=predict(program,h,m,k)
                    extra=f(program.__globals__,h,m,k)
                    if "check_main" in extra:
                        np.testing.assert_allclose(extra.pop("check_main"),main,atol=1.e-8)
                    if "check_alt" in extra:
                        np.testing.assert_allclose(extra.pop("check_alt"),alt,atol=1.e-8)
                    r=dict(section=str(label),start=int(i),true=p.get(i),sd=p.scale,main=main,alt=alt,
                           last=m(np.tile(h[-1,:6],(15,1))),recent=m(h[-15:,:6]))
                    r.update({n:float(v) if v is not None else None for n,v in extra.items()})
                    rows.setdefault(item,[]).append(r)
    return rows

def cell(tag,rows):
    if not rows:return {"n":0}
    def diff(row,key):
        return abs(row[key]-row["true"])/row["sd"]
    def sd(key,subset=rows):
        values=[diff(r,key) for r in subset if r[key] is not None]
        return float(np.mean(values)) if values else None
    y={k:sd(k) for k in rows[0] if k not in ("section","start","true","sd") and not k.startswith("meta_")}
    rules={"Z1":["recent","last","alt","reverse"],"Z2":["recent","alt"],
           "Z3":["recent","last","alt"],"Z4":["recent","last","alt"],
           "Z5":["recent","last","alt"],"Z6":["recent","last_valid","alt","no_drift","reverse"]}
    main=y["main"]
    a=tag[:2]
    passed=all(main<y[k] for k in rules[a])
    out=dict(n=len(rows),errors=y,core=passed)
    if a=="Z1":
        q=np.array_split(sorted(rows,key=lambda r:r["meta_speed"]),4)
        gains=[sd("zero",g)-sd("main",g) if len(g) else None for g in q]
        out.update(no_local=y["plain"]<y["plain_alt"],quartile_gain=gains,
            sign_gain=.5*(y["alt"]-y["sign"]+y["size"]-main),
            size_gain=.5*(y["alt"]-y["size"]+y["sign"]-main))
    if a=="Z2":
        out.update(direction=main<y["reverse"],strong=all(main<y[k] for k in ("fixed_speed","swap_decay","separate")))
    if a=="Z3":
        valid=[r for r in rows if r["meta_direction"] is not None]
        out.update(n_direction=len(valid),correct=sum(int((r["true"]-r["meta_reference"])*r["meta_direction"]>0) for r in valid))
    if a=="Z4":
        steep=[r for r in rows if r["meta_steep"]]
        flat=[r for r in rows if not r["meta_steep"]]
        out.update(steep_n=len(steep),steep_gain=sd("alt",steep)-sd("main",steep) if steep else None,
                   gentle_gain=sd("alt",flat)-sd("main",flat) if flat else None,
                   free_within=main<=y["free"]+.003,phase=main<y["shifted6"])
    if a=="Z5":
        out["beats_daily"]=main<y["daily"]
    if a=="Z6":
        disagree=[r for r in rows if r["meta_opposite"]]
        swap=[r for r in rows if r["borrow_phase"] is not None]
        out.update(opposed_n=len(disagree),opposed_main=sd("main",disagree),opposed_alt=sd("alt",disagree),
                   swap_n=len(swap),matched_main=sd("main",swap),swapped=sd("borrow_phase",swap))
    return out

def quarter(x,stage):
    chosen=STAGES[stage]
    valid=set(starts(x,0,len(x)))
    def point(i):
        b=x[i:i+15,:6]
        return np.array([np.sqrt(np.sum(b*b)/30.)-95.,(np.mean(b[:,1]-b[:,4])+2)/1.2])
    def ray(i):
        a=W*(i+7-150.)
        return np.array([np.cos(a),-np.sin(a)])
    def result(inside):
        valid_times=[]
        areas=[]
        radial,total=0.,0.
        for j in range(*chosen,15):
            i=j-360
            if inside and i<chosen[0]:continue
            if not {i,j,i-1440,j-1440}<=valid:continue
            u=point(i)-point(i-1440)
            v=point(j)-point(j-1440)
            areas.append(float(u[1]*v[0]-u[0]*v[1]))
            valid_times.append(j)
            radial+=(u@ray(i))**2+(v@ray(j))**2
            total+=u@u+v@v
        return dict(n=len(areas),right=sum(int(s>0) for s in areas),endpoints=valid_times,
                    radial=float(radial/total) if total else None)
    return dict(both_inside=result(True),last_inside=result(False))

def phases(x,lo):
    # A separate supplementary uninterrupted 24h interval, not D or U alone.
    hi=lo+1440
    assert hi<=len(x)
    I=np.array(starts(x,lo,hi))
    times=np.arange(lo,hi)[x[lo:hi,6:].all(axis=1)]
    def fit(t,y):
        a=np.column_stack([np.ones(len(t)),np.cos(W*t),np.sin(W*t)])
        s,c=np.linalg.lstsq(a,np.asarray(y),rcond=None)[0][1:]
        return float(np.hypot(c,s)),float(np.arctan2(c,s)*12/np.pi)
    out=dict(start=int(lo),minutes=len(times),blocks=len(I))
    if len(I)>=72:
        h=np.array([x[i:i+15,:][:,[1,4]].mean(0) for i in I])
        v=[fit(I+7,h[:,j])[0] for j in (0,1)]
        out["ratio"]=max(v)/min(v) if min(v)>0 else None
        for z in ("Z4","Z5"):
            f=[load(z+"_"+k,"measure") for k in ("q","r")]
            v=[fit(I+7,[m(x[i:i+15,:6]) for i in I]) for m in f]
            if v[0][0] and v[1][0]:
                diff=(v[1][1]-v[0][1])%24
                out[z+"_hours"]=diff if z=="Z4" else ((-diff-12)%24-12 or 0.)
                if z=="Z5" and out["Z5_hours"]==-12:out["Z5_hours"]=12.
    if len(times)>=1296:
        a=fit(times,x[times,1]-x[times,4])
        b=fit(times,np.sum(x[times,:6]**2,axis=1)/(1600*np.pi))
        out["Z3_hours"]=(b[1]-a[1])%24 if a[0]*b[0] else None
        # Additional geometry later noted by Z3. Same minute mask for every term.
        u,v=[fit(times,x[times,j]) for j in (1,4)]
        y=fit(times,(x[times,1]+x[times,4])/2)
        if min(u[0],v[0],y[0],a[0],b[0])>0:
            frac=abs(u[0]**2-v[0]**2)/(u[0]**2+v[0]**2)
            gap=abs((b[1]-y[1]+12)%24-12)
            floor=float(np.arcsin(frac)*12/np.pi)
            diff=abs((b[1]-a[1])%12-6)
            assert diff>=floor-gap-1.e-9
            out["Z3_minute_geometry"]=dict(amp19=u[0],amp18=v[0],floor=floor,slip=gap,
                                           adjusted=max(0.,floor-gap),distance=diff)
    return out

def run(stage,suffix=None):
    data=compute(stage,suffix)
    Path("first-paths-"+stage+".json").write_text(json.dumps(data,allow_nan=False,separators=(",",":")),encoding="ascii")
    out={}
    for s in (["1","2"] if stage=="dev" else [stage]):
        out[s]={name:cell(name,[r for r in seq if r["section"]==s]) for name,seq in data.items()}
    if stage=="U":
        d=json.loads(Path("first-paths-D.json").read_bytes())
        out["combined"]={name:cell(name,d[name]+seq) for name,seq in data.items()}
    if stage=="dev":
        out["dev_combined"]={name:cell(name,seq) for name,seq in data.items()}
    x=build(suffix)
    for s in ([1,2] if stage=="dev" else [stage]):
        out["quarter_"+str(s)]=quarter(x,s)
    if stage=="dev":
        out["progression"]=[phases(x,i) for i in range(0,8640,1440)]
    if stage=="U":
        out["supplement_day"]=phases(x,8640)
    Path("first-results-"+stage+".json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")
    return out

if __name__=="__main__":run(*sys.argv[1:])
