# Supplementary: driven x-oscillator of Vo et al. eq. (2), k=0.33, w=2.77, IC (0.1,0.1,0.1,0.1)
import numpy as np
from scipy.integrate import solve_ivp
k, w = 0.33, 2.77
def rhs(t, s, A):
    x, y, z, u = s
    return [y, -k*k*x + y*np.cos(x) + A*z, w*u, w*(-k*k*z + u*np.cos(z))]
def ev(t, s, A): return s[0]
ev.direction = 1
J = np.array([[0,1,0,0],[-k*k,1,0.1,0],[0,0,0,w],[0,0,-w*k*k,w]])
print('4D Jacobian eigenvalues at origin (A=0.1):', np.sort(np.linalg.eigvals(J).real))
Tz = 24.0086114220/w
for A in [0.0, 0.01, 0.03, 0.05, 0.1]:
    for tm in [1200.0, 6000.0]:
        sol = solve_ivp(rhs, (0, 600+tm), [0.1]*4, args=(A,), method='DOP853', rtol=1e-11, atol=1e-12, events=ev)
        te = sol.t_events[0]; te = te[te > 600]
        d = np.diff(te)
        print(f'A={A} window={tm}: n={len(d)} T_mean={d.mean():.6f} min={d.min():.4f} max={d.max():.4f} T_mean/T_z={d.mean()/Tz:.5f}')
