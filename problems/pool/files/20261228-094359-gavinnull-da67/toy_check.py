# Independent re-implementation of the linear bifacial toy model described in the record (sec. 4 of draft.artifact):
# P = eta_f*A*(G_f + phi*G_r); eta_f=1/5, phi=4/5, A=2 m^2; G_f = 1000*(1-|t-12|/6) W/m^2 on [6,18] h,
# G_r = 150 - G_f/10 W/m^2 on [6,18] h (closed interval), 0 otherwise. Exact rationals.
from fractions import Fraction as Fr
eta, phi, A = Fr(1, 5), Fr(4, 5), Fr(2)
Gf = lambda t: Fr(1000) * (1 - abs(t - 12) / Fr(6)) if 6 <= t <= 18 else Fr(0)
Gr = lambda t: Fr(150) - Gf(t) / 10 if 6 <= t <= 18 else Fr(0)
P = lambda t, bi=True: eta * A * (Gf(t) + (phi * Gr(t) if bi else 0))
# exact integrals: triangle area and rectangle minus scaled triangle
Hf = Fr(1, 2) * 12 * 1000
Hr = 150 * 12 - Hf / 10
print('H_f, H_r [Wh/m^2] =', Hf, Hr, '; exact BG_E =', phi * Hr / Hf, '; exact E_bi [Wh] =', eta * A * (Hf + phi * Hr))
hrs = [Fr(h) for h in range(25) if Gf(Fr(h)) > 0]
bgp = [phi * Gr(t) / Gf(t) for t in hrs]
print('hours with G_f>0:', len(hrs), '; BG_P min/max =', min(bgp), max(bgp), '; unweighted mean =', sum(bgp) / len(bgp), float(sum(bgp) / len(bgp)))
print('BG_P(12) =', phi * Gr(Fr(12)) / Gf(Fr(12)), '; BG_P(6.5) =', phi * Gr(Fr(13, 2)) / Gf(Fr(13, 2)))
for dt in (Fr(1), Fr(1, 2), Fr(1, 4)):
    ts = [k * dt for k in range(int(24 / dt) + 1)]
    trap = lambda bi: sum((P(a, bi) + P(b, bi)) / 2 * dt for a, b in zip(ts, ts[1:]))
    left = sum(P(t) * dt for t in ts[:-1])
    print(f'dt={dt} h: trap E_bi={trap(True)} Wh, left-rect E_bi={left} Wh, BG_E(trap)={trap(True)/trap(False)-1}')
    if dt == Fr(1, 4):
        raw = sum(P(t) for t in ts[:-1]); print('  15-min W samples summed without dt:', raw, '; ratio', raw / left)
p12 = P(Fr(12))
print('noon P [W] =', p12, '; P/(A G_f) =', p12 / (A * Gf(Fr(12))), '; P/(A(G_f+G_r)) =', p12 / (A * (Gf(Fr(12)) + Gr(Fr(12)))),
      '; P/(2A G_f) =', p12 / (2 * A * Gf(Fr(12))))
print('rel. change vs eta_f: front-norm', p12 / (A * Gf(Fr(12))) / eta - 1, '; total-norm', p12 / (A * (Gf(Fr(12)) + Gr(Fr(12)))) / eta - 1)
print('G_r/G_f needed for BG_P=3/10 at phi=4/5:', Fr(3, 10) / phi)