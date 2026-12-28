"""Re-evaluate the single negative scan value of check_eq24_29.py at higher precision,
and rescan x x' < 0 using the cancellation-free form (2/pi) sin(nu pi) K_nu(z)."""
import mpmath as mp
import sys

# reuse only the G24 definition: exec its source up to the scan section
src = open(sys.argv[1]).read().split('print("== 1.')[0]
ns = {}
exec(src, ns)
G24 = ns["G24"]

for dps in (40, 80, 200):
    mp.mp.dps = dps
    print(f"dps={dps}: G24(2.96, -0.3, eta=-0.9, chit=0.01) =", mp.nstr(G24("2.96", "-0.3", "-0.9", "0.01"), 8))

mp.mp.dps = 40


def G24K(x, xp, eta, chit):
    x, xp, eta, chit = map(mp.mpf, (x, xp, eta, chit))
    q = 2 + eta
    nu = (1 + eta) / q
    a = q**2 * chit
    u, up = abs(x), abs(xp)
    z = 2 * (u * up) ** (q / 2) / a
    return ((u * up) ** ((1 + eta) / 2) / (q * chit) * mp.exp(-(u**q + up**q) / a)
            * 2 / mp.pi * mp.sin(nu * mp.pi) * mp.besselk(nu, z))


neg = 0
mn = None
for eta in ["-0.999", "-0.9", "-0.5", "-0.1", "0", "0.5", "1", "3", "10"]:
    for chit in ["0.01", "1", "100"]:
        for xp in ["-2", "-0.3", "0.7", "3"]:
            L = 4 * max(abs(float(xp)), float(mp.mpf(chit) ** (1 / (2 + float(eta)))), 1)
            for i in range(401):
                x = -L + 2 * L * i / 400
                if x * float(xp) < 0:
                    v = G24K(x, xp, eta, chit)
                    if v <= 0:
                        neg += 1
                    if mn is None or v < mn:
                        mn = v
print("K-form rescan of x x' < 0 points: nonpositive count =", neg, " min =", mp.nstr(mn, 5))
