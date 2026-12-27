"""Back out Nu_L from Table-3 R using Eqs (2)-(6) for several fin-conductivity choices (eta from Eq. 6, or eta=1)."""
import json, sys, math
from scipy.special import i0, i1
from scipy.optimize import brentq
rows = json.load(open(sys.argv[1]))
D, L, t, kf = 0.06, 0.05, 0.001, 0.026
def R_of(Nu, H, N, ks):
    h = Nu*kf/L
    Ab = math.pi*L*D - t*L*N
    Af = (t+L)*H + math.sqrt(L**2+H**2)*t
    if ks is None: eta = 1.0
    else:
        x = math.sqrt(2*h*t/ks)*H/t
        eta = 2/x*i1(x)/i0(x)
    return 1/(h*(Ab+eta*N*Af))
for ks in (None, 220.0, 138.0):
    devs = []
    for i, r in enumerate(rows, 1):
        H, N, q, dT, dTe, R, Re, U, Ue = r
        nu = brentq(lambda z: R_of(z, H, N, ks)-R, 0.01, 1000)
        devs.append((100*(nu/U-1), i, nu, U))
    a = [abs(d[0]) for d in devs]
    # rounding test: U printed to 2 dp (or fewer); R printed to 2 dp -> propagate R +-0.005
    n_round = 0
    for d, r in zip(devs, rows):
        H, N, q, dT, dTe, R, Re, U, Ue = r
        lo = brentq(lambda z: R_of(z, H, N, ks)-(R+0.005), 0.01, 1000)
        hi = brentq(lambda z: R_of(z, H, N, ks)-(R-0.005), 0.01, 1000)
        if lo - 0.005 <= U <= hi + 0.005: n_round += 1
    mx = max(devs, key=lambda d: abs(d[0]))
    mean = sum(d[0] for d in devs)/len(devs)
    print(f"ks={ks}: max|dev|={max(a):.3f}% (row {mx[1]}), mean dev={mean:+.3f}%, rows consistent with R,U rounding: {n_round}/75")
