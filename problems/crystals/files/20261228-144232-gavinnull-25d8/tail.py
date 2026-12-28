"""Rigorous (Arb) bound tau_tail for the bonds with r > RFIX (path argument, see proof Sec. 5).

tau_tail = (1/6) max( sum m_X L_X n_IP(X), sum m_X L_X n_OP(X) ) over bonds X from an A site, r>RFIX,
m_X >= negative part of the analytic minorant, L_X = n_IP + n_OP, n_OP=|k|, n_IP=max(|m1|,|m2|,|m1+m2|).
Explicit sum for RFIX < r <= R2, integral bound beyond R2.
"""
import sys
from fractions import Fraction as Fr
from flint import arb, ctx
ctx.prec = 80

A = arb('0.971273859360120079'); H = arb('0.792930158304216437')
AF = Fr('0.971273859360120079'); HF = Fr('0.792930158304216437')

def tail(delta, RFIX, R2):
    rho = 2 * arb(delta) * A
    S_ip = arb(0); S_op = arb(0); gmin = None; cnt = 0
    M = int(R2 / 0.8) + 3
    R2sq = Fr(R2) ** 2; RFsq = Fr(RFIX) ** 2; A2 = AF * AF / 12; H2 = HF * HF
    for k in range(-M, M + 1):
        eps = k % 2
        for m2 in range(-2 * M, 2 * M + 1):
            j = 3 * m2 + eps
            for m1 in range(-2 * M, 2 * M + 1):
                i = 2 * m1 + m2 + eps
                qf = A2 * (3 * i * i + j * j) + H2 * k * k     # exact rational r^2
                if qf <= RFsq or qf > R2sq:
                    continue
                q = arb(qf.numerator) / qf.denominator
                r = q.sqrt()
                wpq = -6 / q ** 7 + 6 / q ** 4
                mbar = 12 * (2 * r + rho) ** 2 / (r - rho) ** 10 - wpq
                g_lo = wpq - 12 * (rho ** 2 + 2 * r * rho) / (r - rho) ** 10
                if not g_lo > 0:
                    raise ValueError('transverse coefficient not positive')
                mbar = (mbar + abs(mbar)) / 2          # rigorous max(mbar, 0)
                nop = abs(k); nip = max(abs(m1), abs(m2), abs(m1 + m2)); L = nop + nip
                S_ip += mbar * L * nip; S_op += mbar * L * nop; cnt += 1
    # beyond R2: f(r) <= C r^-6 with C=(1/6)*mmax*(2.415+1.155/R2)^2, packing balls radius rho0
    rho0 = arb('0.4855')                     # half of the minimal distance (> 0.9711)
    Vb = 4 * arb.pi() * rho0 ** 3 / 3
    R2a = arb(R2)
    cmax = 12 * (2 + rho / R2a) ** 2 / (1 - rho / R2a) ** 10   # m_X <= cmax r^-8 for r>R2
    C = cmax * (arb('2.415') + arb('1.155') / R2a) ** 2       # m L^2 <= C r^-6
    umin = R2a - 2 * rho0
    integral = 4 * arb.pi() / Vb * (1 + rho0 / umin) ** 2 / (3 * umin ** 3)
    far = C * integral
    tau = (S_ip + S_op + abs(S_ip - S_op)) / 12 + far / 6
    return cnt, S_ip / 6, S_op / 6, far / 6, tau

if __name__ == '__main__':
    delta = sys.argv[1]; R2 = int(sys.argv[3]) if len(sys.argv) > 3 else 40
    for RF in sys.argv[2].split(','):
        cnt, a1, a2, f, tau = tail(delta, float(RF), R2)
        print('delta', delta, 'RFIX', RF, 'R2', R2, 'bonds', cnt, 'IP', a1.str(6), 'OP', a2.str(6), 'beyond', f.str(4), 'tau_tail <=', tau.upper().str(8))
