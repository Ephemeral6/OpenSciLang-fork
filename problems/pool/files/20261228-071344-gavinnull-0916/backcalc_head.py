# Back-calculate head from Deng et al. 2022 (Front. Energy Res. 10:911874) Table 6 using Eq.(1)-(2):
# n11 = n*D2/sqrt(H), Q11 = Q/(D2^2*sqrt(H)); D2 = 0.250 m (Table 1); Hr = 59.8 m (Table 1).
from collections import defaultdict
D2, D1, Hr = 0.250, 0.556, 59.8
rows = [("OP6-1",-32.86,-35.46,-639.84),("OP6-2",-70.84,-35.7,-639.9),("OP6-3",-206.66,-35.58,-639.88),
("OP6-4",-348.46,-38.01,-639.87),("OP14-1",-76.6,-36.2,-599.92),("OP14-2",-211.07,-36.25,-599.95),
("OP14-3",-336.93,-36.03,-599.91),("OP14-4",-504.33,-37.78,-599.85),("OP18-1",-115.21,-36.51,-599.93),
("OP18-2",-192.84,-36.42,-599.89),("OP18-3",-322.74,-36.26,-599.89),("OP18-4",-540.4,-38.32,-599.84),
("OP20-1",-96.4,-37.04,-599.92),("OP20-2",-240.96,-36.62,-599.86),("OP20-3",-467.41,-37.14,-599.86),
("OP20-4",-704.83,-40.17,-599.92)]
def head(n, n11, D): return (n*D/n11)**2
print("op      n11      n        H(D2) m  dH_round m  Q(D2) L/s  H/Hr   H(D1) m")
res = {}
for op,q11,n11,n in rows:
    H = head(n,n11,D2)
    # rounding interval: n11 +-0.005, n +-0.005
    Hs = [head(n+a,n11+b,D2) for a in (-.005,.005) for b in (-.005,.005)]
    dH = (max(Hs)-min(Hs))/2
    Q = q11*D2**2*H**0.5
    res[op] = (H,dH,n)
    print(f"{op:7s} {n11:7.2f} {n:8.2f} {H:9.3f} {dH:9.4f} {Q:9.2f} {H/Hr:6.3f} {head(n,n11,D1):8.2f}")
print("\nGroups with identical printed n:")
g = defaultdict(list)
for op,(H,dH,n) in res.items(): g[n].append(op)
for n,ops in sorted(g.items()):
    if len(ops)>1:
        Hs=[res[o][0] for o in ops]
        print(n, ops, [round(h,3) for h in Hs], f"spread={max(Hs)-min(Hs):.3f} m ({(max(Hs)/min(Hs)-1)*100:.2f}%)")
Hall=[v[0] for v in res.values()]
print(f"\nAll Table 6 rows: H range {min(Hall):.3f}-{max(Hall):.3f} m (D2); rated Hr={Hr}")
print(f"Rated-head check: n11 at Hr for n=599.92: {599.92*D2/Hr**0.5:.3f}; for n=639.84: {639.84*D2/Hr**0.5:.3f}")
# negative control: synthetic row at Hr must return Hr
n11s = 600*D2/Hr**0.5; print("control H(n=600,n11=n*D2/sqrt(Hr)) =", round(head(600,n11s,D2),6))
