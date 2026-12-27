# Independent check of eqs. (48)-(49) of Olivar-Romero & Rosas-Ortiz, Symmetry 2018, 10, 524.
# Complementary equation u_tt = kappa * D^1 u (Riesz, symbol -|k|), u(x,0)=mu*delta(x), u_t(x,0)=0.
# Fourier: u_hat = (mu/sqrt(2pi)) cos(t sqrt(kappa|k|))  =>  u = (mu/pi) int_0^inf cos(kx) cos(a sqrt(k)) dk, a=t sqrt(kappa).
# Abel/analytic continuation gives  u = -(mu/pi) Re[ a p^{-3/2} F(a/(2 sqrt p)) ],  p = -i|x|, F = Dawson function,
# F(y) = (sqrt(pi)/2) exp(-y^2) erfi(y) = -i (sqrt(pi)/2) exp(-y^2) erf(i y).
# Usage: python -I check_uc.py
import mpmath as mp
mp.mp.dps = 40

def u_series48(x, t, kap=1, mu=1, N=400):
    x = abs(mp.mpf(x)); t = mp.mpf(t)
    s = mp.mpf(0)
    for n in range(N):
        s += mp.gamma(n + 1) / (mp.gamma(4*n + 3) * mp.gamma(-n - mp.mpf(1)/2)) * (2*kap*t**2/x)**(2*n)
    return -2*mu*kap/mp.sqrt(mp.pi) * (t/x)**2 * s

def u_closed(x, t, kap=1, mu=1):
    x = abs(mp.mpf(x)); a = mp.mpf(t)*mp.sqrt(kap)
    p = -1j*x
    y = a/(2*mp.sqrt(p))
    F = -1j*mp.sqrt(mp.pi)/2*mp.exp(-y**2)*mp.erf(1j*y)
    return -(mu/mp.pi)*mp.re(a*p**mp.mpf(-1.5)*F)

def u_gauss(x, t, sig, kap=1, mu=1):
    # Gaussian-smoothed delta of width sig: absolutely convergent Fourier integral, computed by quadrature.
    x = mp.mpf(x); a = mp.mpf(t)*mp.sqrt(kap)
    f = lambda q: 2*q*mp.exp(-sig**2*q**4/2)*mp.cos(x*q**2)*mp.cos(a*q)   # k = q^2
    L = (40/sig**2)**0.25
    pts = mp.linspace(0, L, 400)
    return mu/mp.pi*mp.quad(f, pts)

print("1) series (48) vs closed form (Dawson/erf), kappa=mu=1")
for (x, t) in [(1, 0.1), (1, 0.5), (1, 1), (0.5, 1), (1, 2), (0.3, 1.5), (2, 3), (-1, 1)]:
    s = u_series48(x, t); c = u_closed(x, t)
    print(f"x={x:5} t={t:4} xi=t^2/|x|={t*t/abs(x):7.3f}  series={mp.nstr(s,15):>22}  closed={mp.nstr(c,15):>22}  diff={mp.nstr(abs(s-c),3)}")

print("2) closed form vs Gaussian-regularized direct Fourier quadrature (sigma -> 0)")
for (x, t) in [(1, 0.5), (1, 1), (1, 2)]:
    c = u_closed(x, t)
    row = []
    for sig in [mp.mpf('0.04'), mp.mpf('0.02'), mp.mpf('0.01')]:
        row.append(u_gauss(x, t, sig))
    rich = (4*row[2]-row[1])/3
    print(f"x={x} t={t}: closed={mp.nstr(c,12)}  quad(sig=.04,.02,.01)={[mp.nstr(r,10) for r in row]}  Richardson={mp.nstr(rich,10)}  rel.diff={mp.nstr(abs(rich-c)/abs(c),3)}")

print("3) negative control: series with Gamma(4n+3) replaced by Gamma(4n+2)")
def u_bad(x, t, N=200):
    x = mp.mpf(x); t = mp.mpf(t)
    return -2/mp.sqrt(mp.pi)*(t/x)**2*mp.fsum(mp.gamma(n+1)/(mp.gamma(4*n+2)*mp.gamma(-n-mp.mpf(1)/2))*(2*t**2/x)**(2*n) for n in range(N))
print("x=1,t=1 bad series:", mp.nstr(u_bad(1, 1), 12), " closed:", mp.nstr(u_closed(1, 1), 12))

print("4) eq (49): leading term mu*kappa/(2 pi) (t/x)^2 vs full, small xi")
for xi in ['0.001', '0.01', '0.1', '0.5']:
    t = mp.sqrt(mp.mpf(xi)); full = u_closed(1, t); lead = t**2/(2*mp.pi)
    print(f"xi={xi}: full={mp.nstr(full,12)} lead={mp.nstr(lead,12)} rel.err={mp.nstr((lead-full)/full,4)}")

print("5) zeros of u_C in xi = kappa t^2/|x| (x=1, mu=kappa=1): first sign changes of closed form")
prev = u_closed(1, mp.sqrt(mp.mpf('0.01'))); xs = []
grid = [mp.mpf(i)/100 for i in range(2, 4001)]
lastx = grid[0]
for xi in grid:
    v = u_closed(1, mp.sqrt(xi))
    if v*prev < 0:
        xs.append(mp.findroot(lambda z: u_closed(1, mp.sqrt(z)), (lastx, xi), solver='bisect'))
    prev = v; lastx = xi
print("zeros (xi):", [mp.nstr(z, 8) for z in xs[:8]], "count up to xi=40:", len(xs))
# truncated series through xi^2 order: u ~ (1/2pi)(t/x)^2 [1 - xi^2/(2^2 *5!!/(... ))]; compute its root
c1 = mp.gamma(2)/(mp.gamma(7)*mp.gamma(-1.5))*4 / (mp.gamma(1)/(mp.gamma(3)*mp.gamma(-0.5)))
print("two-term truncation 1 + c1*xi^2 with c1 =", mp.nstr(c1, 12), " root xi =", mp.nstr(mp.sqrt(-1/c1), 10))

print("6) mass check: integral of u over x at t=1 (should be mu=1)")
# near x=0 substitute w=1/x; integrand oscillates like cos(w/4)/sqrt(w): use quadosc with period 8*pi
I1 = mp.quad(lambda x: u_closed(x, 1), [1, 10, 100, mp.inf])
I0 = mp.quadosc(lambda w: u_closed(1/w, 1)/w**2, [1, mp.inf], period=8*mp.pi)
print("   2*int_0^inf u dx =", mp.nstr(2*(I0+I1), 10))

print("7) record's stated closed form F(z)=(sqrt(pi z)/2) Re[e^{i(pi/4-z/4)} erf(e^{-i pi/4} sqrt(z)/2)], u=mu F/(pi|x|), vs mine")
def F_rec(z):
    z = mp.mpf(z)
    return mp.sqrt(mp.pi*z)/2*mp.re(mp.exp(1j*(mp.pi/4-z/4))*mp.erf(mp.exp(-1j*mp.pi/4)*mp.sqrt(z)/2))
for z in ['0.01', '1', '8', '12', '15', '40']:
    z = mp.mpf(z); mine = mp.pi*u_closed(1, mp.sqrt(z))
    print(f"z={mp.nstr(z,4)}: F_mine={mp.nstr(mine,15)} F_record_formula={mp.nstr(F_rec(z),15)} diff={mp.nstr(abs(mine-F_rec(z)),3)}")

print("8) eq (24) evaluated term by term with alpha=2, beta=1 (rgamma for poles) vs closed form")
def u24(x, t, al=2, be=1, v2=1, mu=1, K=300):
    x = abs(mp.mpf(x)); t = mp.mpf(t)
    s = mp.fsum(mp.gamma((1+be*k)/mp.mpf(2))*mp.rgamma(1+al*k)*mp.rgamma(-be*mp.mpf(k)/2)*(-(2**be)*v2*t**al/x**be)**k for k in range(1, K))
    return mu/(mp.sqrt(mp.pi)*x)*s
for (x, t) in [(1, 1), (0.5, 1), (1, 2)]:
    print(f"x={x} t={t}: eq24={mp.nstr(u24(x,t),15)} closed={mp.nstr(u_closed(x,t),15)}")

print("9) large-z: F(z) - (sqrt(pi z)/2) cos(pi/4 - z/4)")
for z in [20, 50, 100, 400]:
    z = mp.mpf(z); F = mp.pi*u_closed(1, mp.sqrt(z))
    print(f"z={int(z)}: F={mp.nstr(F,10)} asym={mp.nstr(mp.sqrt(mp.pi*z)/2*mp.cos(mp.pi/4-z/4),10)} diff={mp.nstr(F-mp.sqrt(mp.pi*z)/2*mp.cos(mp.pi/4-z/4),6)}")
