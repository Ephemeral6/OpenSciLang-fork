"""Post-verification comparisons. No imported submission code.
Use after verify513.py has written its console output to results.txt.
The least-squares diagnostic at the end is floating point and is not a bound.
"""
import math
import re
import runpy
from fractions import Fraction as Q
from pathlib import Path

here = Path(__file__).resolve().parent
a = runpy.run_path(str(here / "verify513.py"))
need, fmt, show, direct = [a[key] for key in ("need","fmt","show","direct")]
root = Path("problems/crystals/files")
log = (root / a["MAIN"] / "output.txt").read_text(encoding="utf-8")
ours = (here / "results.txt").read_text(encoding="utf-8")
need("ALL PASS (5)" in ours,"run all first")
chunks = log.split("# negative controls")[0].split("$ python ")[1:]
need(len(chunks)==5,"original positive cases")
values = {}


def cross_check(v):
    """Evaluate the actual FFT cell at a point where the perturbed F is negative.

    Compare with the direct unmerged cosine differences. Prove a negative
    upper bound even with the whole cell's remainder, and test rejection.
    """
    k, eps = map(Q, a["TEST"][v.R][1:])
    C = v.merged()
    grid = math.lcm(*(x.denominator for x in C))
    N, n, m, unit = (a[key] for key in ("N","DEG","SDEG","U"))
    box, mul, add = (a[key] for key in ("box","mul","add"))
    pi = a["pi_interval"]()
    delta = mul(pi, box(Q(grid,N)))
    j = math.floor((k*unit/delta[0]+1)/2)
    t = (box(k*unit/delta[1]-2*j)[0], box(k*unit/delta[0]-2*j)[1])
    need(j>0 and -unit <= t[0] <= t[1] <= unit, "point in cell")
    roots = a["powers"](a["cis"](mul(pi,box(Q(2,N)))),N)
    r = a["ramp_table"](v,C,grid,delta,roots,j+1)[j]
    s = a["shell_table"](v,delta,j+1)[j]
    root = roots[(v.R*grid*j)%N]
    b = [mul(x,a["phase"](root,i-1))
         for i,x in enumerate(a["series"](-v.D,v.R,delta,n))]
    rem = a["rem"]
    errors = (rem(sum(map(abs,C.values())),v.R,delta,n),
              rem(sum(w/x for x,w in v.shells),max(x for x,w in v.shells),delta,m),
              rem(v.D,v.R,delta,n))
    # k^3 * (F - eps/(1+eps)) = k^3 * F_bad/(1+eps).
    poly = a["combine"](v,j,delta,r,s,b,errors,eps/(1+eps))
    y = a["ZERO"]
    for coef in reversed(poly):
        y = add(mul(y,t),coef)
    y = mul(y,box((1+eps)/k**3))
    d = direct(v,k,1+eps)
    need(max(y[0],d[0]) <= min(y[1],d[1]) and max(y[1],d[1]) < 0,
         "negative point FFT vs direct")
    need(t[0]*t[1] > 0, "side")
    try:
        a["prove_half"](poly,a["bernstein_rows"](len(poly)-1),1 if t[0]>0 else -1,j)
    except ValueError as ex:
        need(str(ex).startswith("UNPROVED cell"),"unexpected cell failure")
    else:
        raise ValueError("negative cell passed")
    print("  FFT negative cell rejected, j",j,"overlap direct, F_bad",show(y,19))


for block in chunks:
    R = int(re.search(r"cert-R(\d+)|0b4d-R(\d+)",block).group(0).split("-R")[-1])
    local = ours.split("R=%d sha256_LF="%R)[1].split("PASS R=")[0]
    sample = a["decode"]((root/(a["REF"] if R==14 else a["MAIN"])/
                          f"cert-R{R}.json").read_bytes(),R)
    E0, E1 = re.findall(r"VALID: L <= (-\d+\.\d+)",block)
    need(f"unchanged={E0} scaled={E1}" in local,"objectives")
    w1,w2 = sample.moment(6),sample.moment(12)
    need(fmt(-sample.lam*w1*w1/(2*w2),12,True)==E1,"objective with scaling")
    need(fmt(sample.lam*(w2-2*w1)/2,12,True)==E0,"objective at c=1")
    m0,x0,y0 = re.search(r"M = ([\d.]+);  \[0, (\S+)\].*K = (\d+)",block).groups()
    m,x,y = re.search(r"comparison M=([\d.]+) k0=(\S+) original_K=(\d+)",local).groups()
    need(abs(Q(m0)-Q(m))+Q(1,10**10)<Q(1,2*10**6),"M")
    need(min(Q(x),Q(1,1024))==Q(x0) and y0==y,"original frequency cutoffs")
    need(f"F(0) = {float(sample.origin()):.6e}" in block,"zero")
    need(f"A6 = {float(w1):.15f}  A12 = {float(w2):.15f}" in block,"moment diagnostics")
    need(f"c^6 = A12/A6 = {float(w2/w1):.12f}" in block,"scale diagnostic")
    need(f"shells {len(sample.shells)} ramps {sum(t>0 for _,t in sample.ramps)} " in block,
         "nonzero counts")
    print("R",R, "objective x2, F0, M, k0, K, counts, A6/A12 displays and c^6 match")
    cross_check(sample)
    if R != 14:
        values[R]=float(E1)
    if R == 20:
        v=sample

flag = Q(re.search(r"--lam (\d+/\d+)",log).group(1))
exact = v.lam*Q("1.000001")
print("R20 exact lambda' =",exact, "flag =",flag,"exact - flag =",exact-flag)
need(flag < exact,"log label")
for k in (Q("41.183342"),Q("41.183229708")):
    orig = direct(v,k)
    for label,lam in [("exact",exact),("flag",flag)]:
        z = a["add"](a["ONE"],a["mul"](a["box"](lam/v.lam),a["sub"](orig,a["ONE"])))
        print("k",fmt(k,9),label,show(z,23))
        if k == Q("41.183342"):
            need(z[1] < 0, "both lambda perturbations must be negative")
print("k=2.500972760 w,a times 1.001",show(direct(v,Q("2.500972760"),w=Q("1.001")),22))

# Profile over exponent p. Solve the two linear normal equations after centering.
def fit(p):
    x = [r**(-p) for r in values]
    y = list(values.values())
    xm,ym = sum(x)/4,sum(y)/4
    alpha = sum((s-xm)*(t-ym) for s,t in zip(x,y))/sum((s-xm)**2 for s in x)
    intercept = ym-alpha*xm
    rms = math.sqrt(sum((t-intercept-alpha*s)**2 for s,t in zip(x,y))/4)
    return rms,intercept,alpha

left,right = 1.,3.
for i in range(55):
    u,w = (2*left+right)/3,(left+2*right)/3
    if fit(u)[0]<fit(w)[0]:
        right=w
    else:
        left=u
print("Exploratory regression only (float, no inference)")
for p in (1.5,2.,2.5,(left+right)/2):
    rms,intercept,alpha = fit(p)
    print(f"p={p:.7f} L_inf={intercept:.8f} a={alpha:.7f} rms={rms:.5e}")
