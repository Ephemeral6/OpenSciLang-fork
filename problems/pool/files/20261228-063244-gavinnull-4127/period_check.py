# Independent period check for the driving subsystem of Vo et al. (2019) Entropy 21:535, eq. (2):
#   z' = w*u,  u' = w*(-k^2 z + u cos z),  k = 0.33
import sys, numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
k = 0.33

def rhs(t, s, w):
    z, u = s
    return [w*u, w*(-k*k*z + u*np.cos(z))]

def sec(t, s, w):  # upward crossing of z = 0 (u > 0)
    return s[0]
sec.direction = 1

def period(z0, u0, w, t_trans, t_meas, rtol=1e-12, atol=1e-13):
    sol = solve_ivp(rhs, (0, t_trans), [z0, u0], args=(w,), method='DOP853', rtol=rtol, atol=atol)
    s = sol.y[:, -1]
    sol = solve_ivp(rhs, (0, t_meas), s, args=(w,), method='DOP853', rtol=rtol, atol=atol, events=sec)
    te = sol.t_events[0]; ye = sol.y_events[0]
    d = np.diff(te)
    return d, ye[:, 1], np.max(np.abs(sol.y[0]))

print('linearization at origin, w=1: roots of l^2 - l + k^2 =', np.roots([1, -1, k*k]))
print('discriminant 1-4k^2 =', 1-4*k*k)
for w in [1.0, 2.77]:
    for tol in [(1e-10, 1e-11), (1e-12, 1e-13)]:
        d, ucross, amp = period(1e-3, 0.0, w, 3000/w, 2000/w, *tol)
        print(f'w={w} tol={tol[0]:.0e}: n={len(d)} T mean={d.mean():.10f} std={d.std():.2e} last={d[-1]:.10f} '
              f'u at z=0 cross={ucross[-1]:.8f} max|z|={amp:.6f}')
# outer cycles for context (w=1): start further out
for z0 in [3.0, 9.0, 15.0]:
    d, ucross, amp = period(z0, 0.0, 1.0, 4000, 2000)
    print(f'w=1 start z0={z0}: T={d[-1]:.8f} max|z|={amp:.6f}')
# high-precision cross-check of innermost period with mpmath taylor ODE
mp.mp.dps = 30
d, ucross, amp = period(1e-3, 0.0, 1.0, 3000, 500)
u0 = mp.mpf(ucross[-1])
def F(t, s):
    return [s[1], -mp.mpf(k)**2*s[0] + s[1]*mp.cos(s[0])]
# Newton on return map z=0 section: find u0 so that orbit returns to (0,u0); here just measure return time from converged u0
f = mp.odefun(F, 0, [mp.mpf(0), u0], tol=mp.mpf(10)**-20, degree=30)
# locate second zero crossing (upward) near T
Tg = mp.mpf(d[-1])
z_at = lambda t: f(t)[0]
Tz = mp.findroot(z_at, Tg)
print('mpmath return time from converged section point:', mp.nstr(Tz, 15), ' u(T)=', mp.nstr(f(Tz)[1], 15), ' u0=', mp.nstr(u0, 15))
print('24.00861/2.77 =', 24.00861/2.77)
