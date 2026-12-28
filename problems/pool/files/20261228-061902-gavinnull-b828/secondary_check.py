# Secondary items: integer predicate, high-frequency limit, sampled ||exp(-(i w M0 + N0) t)||_2,
# H-weighted energy bound, and h'(0)=0 case against the literal componentwise eq (22).
import numpy as np
from scipy.linalg import expm, sqrtm
g = 9.81
def V_rect(u, h, B): return (2/3) * u / np.sqrt(g*h) * B / (B + 2*h)
print("integer predicate 4 u^2 B^2 > 9*9810*h*(B+2h)^2 (u mm/s; h,B mm)")
for ui, hi, bi in [(0,1000,10000),(1000,1000,10000),(12000,1000,10000),(3654,500,10000),(3655,500,10000),(148,1,10000),(149,1,10000)]:
    L = 4*ui*ui*bi*bi; Rr = 9*9810*hi*(bi+2*hi)**2
    print(f"  u={ui} h={hi} B={bi} int={L>Rr} V={V_rect(ui/1000, hi/1000, bi/1000):.6f} (V>1: {V_rect(ui/1000, hi/1000, bi/1000)>1})")
M = 2**32 - 1
print("  bits of 9*9810*M*(3M)^2:", (9*9810*M*(3*M)**2).bit_length(), " bits of 4*65535^2*M^2:", (4*65535**2*M*M).bit_length())
# frozen-coefficient case u=12 m/s, h=1 m, B=10 m, n=0.03
u0, h0, B, n = 12.0, 1.0, 10.0, 0.03
R = B*h0/(B+2*h0); dR = B*B/(B+2*h0)**2
Sf = n*n*u0*u0*R**(-4/3)
dSu = 2*Sf/u0; dSh = (-4/3)*Sf/R*dR
alpha, beta = -g*dSh, g*dSu
D = h0
M0 = np.array([[u0, D],[g, u0]]); N0 = g*np.array([[0,0],[dSh, dSu]])
print(f"alpha={alpha:.9f} beta={beta:.9f} V={V_rect(u0,h0,B):.6f}")
print(f"beta/2 - (alpha/2)sqrt(D/g) = {beta/2 - alpha/2*np.sqrt(D/g):.9f}")
for w in [1e0,1e2,1e4,1e6,1e8]:
    lam = np.linalg.eigvals(1j*w*M0 + N0)   # paper convention: U^ ~ exp(-lambda t)
    E = expm(-(1j*w*M0 + N0)*1.0)
    print(f"  w={w:g}: min Re lambda = {lam.real.min():.9f}, ||exp||_2(t=1) = {np.linalg.norm(E,2):.6f}")
H = np.diag([g, D]); Hs = sqrtm(H).real; Hi = np.linalg.inv(Hs)
print("H M0 symmetric:", np.allclose(H@M0, (H@M0).T))
c = np.linalg.norm(Hs@N0@Hi, 2)
worst = -np.inf
for w in np.concatenate([-np.logspace(-3,8,200), np.logspace(-3,8,200)]):
    for t in [0.1, 1.0, 5.0]:
        P = Hs @ expm(-(1j*w*M0 + N0)*t) @ Hi
        worst = max(worst, np.linalg.norm(P,2)/np.exp(c*t))
print(f"energy bound const ||H^1/2 N0 H^-1/2|| = {c:.6f}; max_w,t ||H^1/2 e^(.) H^-1/2|| / e^(ct) = {worst:.6f} (<=1 expected)")
w = 1.0; Y = expm(-(1j*w*M0 + N0)*0.1) @ np.array([0.0, 1.0])
print(f"h'(0)=0, u^'(0)=1, w=1, t=0.1: |h^'(t)| = {abs(Y[0]):.6f} (>0, so literal ||h'(t)|| <= K1 e^(a1 t)||h'(0)||=0 fails)")
