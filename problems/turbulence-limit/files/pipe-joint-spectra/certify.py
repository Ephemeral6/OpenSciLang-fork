"""Certify endpoint compatibility at all near-wall samples of Zenodo 22769112."""
import csv
from fractions import Fraction as F
import io
import math
from pathlib import Path
import sys
import time
import zipfile

import h5py
import numpy as np

from coupling import J, construct, det, psd, scalar, total, tests
sys.path.insert(0, str(Path(__file__).resolve().parent.parent/"pipe-spectrum-mean"))
from fetch_y import CASES, filename, verify

PRECISION = 10**16


def atan_bounds(q):
    """Alternating series for atan(1/q), q>=5."""
    s = sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(20))
    return s, s+F(1,41*q**41)


def factors(n):
    # Machin's identity bounds pi, hence 2 n / (pi^2 (n-1)).
    a,b = atan_bounds(5)
    c,d = atan_bounds(239)
    lo,hi = 16*a-4*d,16*b-4*c
    f0,f1 = (F(2*n,n-1)/x**2 for x in (hi,lo))
    down,up = math.floor(f0*PRECISION), math.ceil(f1*PRECISION)
    assert up==down+1 and F(down,PRECISION)<f0<f1<F(up,PRECISION)
    return down,up


def data(raw,c):
    path = raw/filename(c)
    sha = verify(path,c)
    with zipfile.ZipFile(path) as z:
        p = np.loadtxt(io.BytesIO(z.read(f"PIPE_Re{c}_RMS.dat")))
        h = len(p)
        ids = np.flatnonzero((p[:,2]>=5)&(p[:,2]<=40))
        assert np.all(np.diff(ids)==1)
        with h5py.File(io.BytesIO(z.read(f"Pipe_Re{c}_energy_spectra.h5")),"r") as f:
            n,t,re = (int(f[key][0,0]) for key in ("Nz","Nt","Reb"))
            u = float(f["u_tau"][0,0])
            assert max(abs(f["R"][:].ravel()[::-1]-p[:,0]))<5.1e-8
            def modes(suffix,count):
                block = np.stack([f["E"+key+"_"+suffix][:, h-1-ids[-1]:h-ids[0]][:,::-1].T
                                  for key in ("rr","rz","zz","tt")],axis=2)
                assert block.shape==(len(ids),count,4) and np.isfinite(block).all()
                return block
            a,b = modes("kt",t),modes("kz",n//2)
    return sha,p,ids,n,t,re,u,a,b


def exact_dyadics(a,b):
    """Use a shared denominator for all binary numbers at one radius."""
    x,y = [[list(map(float.as_integer_ratio,row)) for row in M.tolist()] for M in (a,b)]
    denom = max(max(d for row in X for v,d in row) for X in (x,y))
    def convert(B):
        return [tuple(v*(denom//d) for v,d in row) for row in B]
    return convert(x),convert(y),denom


def close(a,b,beta):
    # Both directions are now in the same integer unit. Use only zero bins
    # to fix tiny mismatches in rr, rz, tt. Match zz by changing A_0.
    A = [tuple(q*PRECISION for q in m) for m in a]
    B = [tuple(q*beta for q in m) for m in b]
    diff = tuple(x-y for x,y in zip(total(A),total(B)))
    assert diff[2] > 0
    A[0] = tuple(v-(diff[k] if k==2 else 0) for k,v in enumerate(A[0]))
    B[0] = tuple(v+(diff[k] if k!=2 else 0) for k,v in enumerate(B[0]))
    assert total(A)==total(B)
    t,u = [m[3] for m in A], [m[3] for m in B]
    assert scalar(t,u)
    return [m[:3] for m in A], [m[:3] for m in B], diff


def shifted(ms, s):
    """Multiply by the denominator before subtracting s from the axial zero."""
    a,b,c = ms[0]
    q = s.denominator
    return [(a*q,b*q,c*q-s.numerator)]+[(x*q,y*q,z*q) for x,y,z in ms[1:]]


def endpoint(ms):
    m = ms[0]
    assert m[0]>0 and det(m)>0
    return F(det(m),m[0])


def probe(C,A,B):
    """Evaluate exact cells and the full zero row and column on selected radii."""
    I = [0,1,len(A)//2,len(A)-1]
    K = [0,1,len(B)//2,len(B)-1]
    for i in I:
        for j in K:
            assert psd(C.cell(i,j))
    for side,goal,count in [(0,A[0],len(B)),(1,B[0],len(A))]:
        cells = [C.cell(0,j) if side==0 else C.cell(j,0) for j in range(count)]
        assert all(psd(x) for x in cells)
        assert total(cells)==goal


def one(a,b,n,u,c,idx,check=False):
    x,y,d = exact_dyadics(a,b)
    unit = F(1,d*PRECISION)/F(u)**2
    certificates = []
    lower,upper = [],[]
    tiny = F(0)
    for q in factors(n):
        A,B,correction = close(x,y,q)
        maxchange = max(abs(correction[k]) for k in (0,1,3))*unit
        tiny = max(tiny,maxchange)
        g,h = endpoint(A),endpoint(B)
        assert g<h
        z = total(A)[2]
        lower.append((z-g)*unit)
        upper.append(z*unit)
        for key,s in [("top",F(0)),("bottom",g)]:
            P,Q = shifted(A,s),shifted(B,s)
            C = construct(P,Q)
            if C is None:
                raise ValueError((c,idx,q,key,"no certificate via this construction"))
            if check:
                probe(C,P,Q)
            certificates.append(dict(case=c, index0=idx, beta_num=q, end=key,
                                     theta_count=len(P), z_count=len(Q),
                                     rr_fix=float(correction[0]*unit),
                                     rz_fix=float(correction[1]*unit),
                                     tt_fix=float(correction[3]*unit),
                                     D=float(correction[2]*unit), cap=float(g*unit),
                                     cap_margin=float((h-g)*unit), gap_count=C.before,
                                     peel=C.g, left=C.left.mass,right=C.right.mass,
                                     exact_corner_check=check))
    assert lower[0]==lower[1] and upper[0]<upper[1]
    return lower[0],upper,tiny,certificates


def save(out, name, rows):
    with (out/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def run(raw,out,cases):
    tests()
    out.mkdir(parents=True,exist_ok=True)
    certificates, intervals, tables = [], [], []
    for c in cases:
        start = time.monotonic()
        sha,p,ids,n,t,re,u,A,B = data(raw,c)
        j = int(ids[np.argmax(p[ids,5])])
        for row,idx in enumerate(ids):
            check = int(idx)==j
            lo,hi,diff,cert = one(A[row],B[row],n,u,c,int(idx),check)
            certificates += cert
            intervals.append(dict(case=c, ReTau=CASES[c], Reb=re, index0=int(idx),
                                  yplus=p[idx,2], profile=p[idx,5],
                                  grid_lower=float(lo), upper_lo=float(hi[0]),upper_hi=float(hi[1]),
                                  lower_exact=str(lo), upper_lo_exact=str(hi[0]),
                                  upper_hi_exact=str(hi[1]), fix_bound=float(diff)))
        rows = [r for r in certificates if r["case"]==c]
        assert len(rows)==4*len(ids)
        before = [r["gap_count"]/J for r in rows]
        after = [(r["left"]+r["right"])/J for r in rows]
        tables.append(dict(case=c,zip_sha256=sha, ReTau=CASES[c],Reb=re, n=n, t=t,
                           n_rows=len(ids), n_cert=len(rows), index_profile_peak0=j,
                           initial_missed=sum(x<1 for x in before),
                           initial_min=min(before), final_min=min(after),
                           peel_min=min(r["peel"]/J for r in rows),
                           peel_max=max(r["peel"]/J for r in rows)))
        print(c, len(rows), min(before), min(after), round(time.monotonic()-start,2),flush=True)
        save(out,"certificates",certificates)
        save(out,"intervals",intervals)
        save(out,"series",tables)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or CASES)
