"""Arithmetic for the limit of the single-pair separation argument (mpmath interval arithmetic).
For a continuous radial positive-definite f on R^3, f(y) = int sinc(|xi||y|) dmu >= m f(0),
m = min_u sin(u)/u.  Any f with f <= V has -f(0)/2 <= L2 <= -9.124146198961
(lj-r36-fft-check), so F = f(0) >= 18.248292397922.  The argument needs
V(s0) - f(s0) > N (F/2 - 8.61); with V(s0) - f(s0) <= V(s0) - m F this forces
N (9.124146198961 - 8.61) < V(s0) - m * 18.248292397922  (for N >= 1).
Enclosure of m: sin(u)/u >= 0 on [0, pi] and on [2k pi, (2k+1) pi]; on [(2k+1) pi, (2k+2) pi], k >= 1,
|sin(u)/u| <= 1/(3 pi) < 0.11.  On (pi, 2 pi) the only critical point solves tan u = u in (pi, 3 pi/2),
where g(u) = tan u - u is increasing (g' = tan^2 u); there sin(u)/u = cos u = -1/sqrt(1 + u^2).
So a sign change of g on [ua, ub] gives m in [-1/sqrt(1 + ua^2), -1/sqrt(1 + ub^2)].
s0 is a squared distance; V(s0) here and in the output means V(sqrt(s0)) = s0^-6 - 2 s0^-3, and f(s0) likewise.
"""
from mpmath import iv, mpf
iv.dps = 30
ua, ub = iv.mpf("4.4934"), iv.mpf("4.4935")
ga, gb = iv.tan(ua) - ua, iv.tan(ub) - ub
assert ga.b < 0 < gb.a and ub.b < 3 * iv.pi.a / 2
m = -1 / iv.sqrt(1 + iv.mpf([ua.a, ub.b]) ** 2)
assert m.b < (-1 / (3 * iv.pi)).a     # the later negative lobes are >= -1/(3 pi) > m
print("sign change of tan u - u on [4.4934, 4.4935]: g(ua) <", mpf(ga.b), ", g(ub) >", mpf(gb.a))
print("m = min sin(u)/u in", m)
L2 = iv.mpf("-9.124146198961"); F = -2 * L2
for s0 in ("0.70", "0.72", "0.735", "0.76"):
    s = iv.mpf(s0); V = s ** -6 - 2 * s ** -3
    Nmax = (V - m * F) / (-L2 - iv.mpf("8.61"))
    print(f"s0 = {s0}: V(s0) in {V}, argument impossible for N > {Nmax}  (upper end {mpf(Nmax.b)})")
