"""Recompute rate comparisons from the 55-row panels and released boundary cells.
Read no raw source table or held-out curve. Independent of the authors' programs.
"""
import csv,json,sys,hashlib,math,itertools
from pathlib import Path
from statistics import fmean
import numpy as np

def get(file):
    return json.loads(Path(file).read_bytes())
def save(file,val):
    p=Path(file)
    data=(json.dumps(val,ensure_ascii=False,indent=1,allow_nan=False)+"\n").encode("utf8")
    if not p.exists():
        with p.open("xb") as f:f.write(data)
    assert p.read_bytes()==data
def pairs_e(e):
    return math.fsum((a-b)**2 for a,b in itertools.combinations(e,2))/len(e)
def rmse(s,n):
    return [math.sqrt(math.fsum(w)/(len(s)*n)) for w in zip(*s)]
def source():
    fields=[]
    for k in ["train","v1","v2"]:
        with Path("panels",k+".csv").open(encoding="ascii") as f:
            t=csv.reader(f)
            next(t)
            for r in t:fields.append([float(u) for u in r])
    assert len(fields)==55
    edge={i:[l,r] for i,l,r in get("boundary-inputs.json")}
    for z in get("partial-bands.json"):
        for i,l,r in zip(z["pair"],z["f630"],z["f5000"]):edge[i]=[l,r]
    ordering={}
    for j,line in enumerate(fields):
        ordering.setdefault(tuple(line[2:4]),[]).append(j)
    labels=[sorted(ids,key=lambda j:fields[j][0]) for k,ids in sorted(ordering.items()) if len(ids)==3]
    assert len(labels)==15
    return fields,edge,labels

def row(fields,edges,group):
    a,b,c=group
    dx=math.log(fields[b][0]/fields[a][0])
    dy=math.log(fields[c][0]/fields[b][0])
    # Uncentered secants. Pairwise losses remove the constant exactly.
    def delta(i,j,step):return [(u-v)/step for u,v in zip(fields[j][4:],fields[i][4:])]
    x=delta(a,b,dx)
    y=delta(b,c,dy)
    changes=[]
    for i,j in zip(edges[a],edges[b]):changes.append(None if i is None or j is None else (j-i)/dx)
    left,right=changes
    full=[left,*x,right]
    minimum=[]
    complete=True
    for k in range(3):
        e=[v-w for v,w in zip(full[k:k+8],y) if v!=None]
        if len(e)!=8:complete=False
        # Minimizing the centered SSE over one unknown residual leaves
        # the centered SSE of the remaining seven known residuals.
        minimum.append(pairs_e(e))
    interior=[pairs_e([v-w for v,w in zip(x[k:k+6],y[1:-1])]) for k in range(3)]
    u=np.asarray(x)-fmean(x)
    v=np.asarray(y)-fmean(y)
    jmat=np.diag(np.ones(7),1)-np.diag(np.ones(7),-1)
    j=float(u@jmat@v)
    # Oriented triangles of three centered curves in adjacent frequency pairs.
    points=np.array([fields[i][4:] for i in group])
    points-=points.mean(1,keepdims=True)
    tri=math.fsum(np.linalg.det(np.column_stack((np.ones(3),points[:,k:k+2]))) for k in range(7))
    assert abs(tri/(dx*dy)-j)<1.e-10
    return dict(ids=group,minimum=minimum,complete=complete,middle=interior,J=j,u=u,v=v,dx=dx,dy=dy)
def validate(data):
    r=get("directions-dev.json")
    b=get("boundary.json")
    m=get("sensitivity.json")
    answer={}
    for s,f in (("original",lambda a:a<43),("additional",lambda a:a>=43),
                ("first_new",lambda a:43<=a<49),("last_new",lambda a:a>=49),("all",lambda a:True)):
        sub=[row for row in data if f(max(row["ids"]))]
        v=r[s]
        J=np.array([q["J"] for q in sub])
        assert max(abs(J-v["original"]["values"]))<1.e-9
        middle=rmse([q["middle"] for q in sub],6)
        assert max(abs(np.array(middle)-v["shift"]["rmse"]))<1.e-10
        summary=dict(n=len(sub),pos=int(sum(J>0)),J=float(sum(J)),six=middle)
        if s in ("original","additional","all"):
            k={"original":"initial","additional":"added","all":"full"}[s]
            complete=[q for q in sub if q["complete"]]
            complete_score=rmse([q["minimum"] for q in complete],8)
            limit=rmse([q["minimum"] for q in sub],8)
            assert max(abs(np.array(complete_score)-b["complete" if k=="full" else k]["summary"]["rmse"]))<1.e-10
            assert max(abs(np.array(limit)-m[k]["min_rmse"]))<1.e-10
            summary.update(eight_complete=complete_score,eight_limits=limit)
        # Solve local regression at all widths with weighted least squares.
        t=np.log([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857])
        for width in (.17,.23,.30):
            scores=[]
            for q in sub:
                diff=q["u"]-q["v"]
                vals=[]
                for center in t:
                    z=t-center
                    w=np.exp(-.25*(z/width)**2)
                    fit=np.linalg.lstsq(np.column_stack((w,w*z)),q["u"]*w,rcond=None)[0]
                    vals.append(float(fit[1]))
                scores.append([pairs_e(q["dy"]*(diff+np.asarray(vals)*(q["dx"]+q["dy"])*sgn/2)) for sgn in [0,-1,1]])
            check=rmse(scores,8)
            assert max(abs(np.array(check)-v["linearized"][str(width)]["rates"]["rmse"]))<1.e-10
            if width==.23:summary["derivative"]=check
        answer[s]=summary
    return answer
def permute(data):
    small=[g for g in data if max(g["ids"])<43]
    f=np.log(np.array([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857]))
    z=f-f.mean()
    proj=np.eye(8)-np.outer(z,z)/(z@z)
    table={}
    for remove in (False,True):
        p=np.stack([g["u"] for g in small]);r=np.stack([g["v"] for g in small])
        if remove:p=p@proj;r=r@proj
        for k in (1,2,3):
            a=p[:,:-k]@r[:,k:].T-p[:,k:]@r[:,:-k].T
            values=[np.trace(a[:,order]) for order in itertools.permutations(range(7))]
            table[f"{int(remove)}-{k}"]=dict(sum=float(values[0]),mean=float(fmean(values)),n=len(values),
                         at_least=int(sum(v>=values[0]-1.e-10 for v in values)),positive=int(sum(a.diagonal()>0)))
    assert [table[k]["at_least"] for k in ("0-1","0-3","1-1","1-3")]==[47,116,113,2134]
    return table
def main():
    z,e,ids=source()
    r=[row(z,e,group) for group in ids]
    out=dict(readings=validate(r),perms=permute(r))
    save("independent-bands.json",out)
    print(out)
if __name__=="__main__":main()
