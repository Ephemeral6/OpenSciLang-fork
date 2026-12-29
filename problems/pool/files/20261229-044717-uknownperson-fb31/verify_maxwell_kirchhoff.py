"""Independent pure-stdlib verifier for pool/legacy-bdaf1ce6967d
(Kirchhoff 1845 / Maxwell 4-regime counterexamples & kernel/kirchhoff audit).

No local file paths, no third-party dependencies, no bare asserts, no Rattle execution.
Run: python verify_maxwell_kirchhoff.py
"""
import cmath
from fractions import Fraction
import math

I16_MIN, I16_MAX = -(1 << 15), (1 << 15) - 1
U16_MAX = (1 << 16) - 1
I32_MIN, I32_MAX = -(1 << 31), (1 << 31) - 1


def solve_linear_frac(a, b):
    n = len(b)
    m = [list(map(Fraction, row)) + [Fraction(rhs)] for row, rhs in zip(a, b)]
    for col in range(n):
        piv = next(r for r in range(col, n) if m[r][col] != 0)
        m[col], m[piv] = m[piv], m[col]
        d = m[col][col]
        m[col] = [x / d for x in m[col]]
        for r in range(n):
            if r != col and m[r][col] != 0:
                fac = m[r][col]
                m[r] = [x - fac * y for x, y in zip(m[r], m[col])]
    return [m[r][n] for r in range(n)]


def solve_bridge(w1, w2, w3, w4, w5, rb=1, e=2, e1=0, e2=0):
    # Arrows: 1:A->C, 2:B->C, 3:A->D, 4:B->D, 5:C->D, b:B->A
    a = [
        [1, 1, 0, 0, -1, 0],     # Node C
        [0, 0, 1, 1, 1, 0],      # Node D
        [-1, 0, -1, 0, 0, 1],    # Node A
        [w1, 0, -w3, 0, w5, 0],  # Loop 1: A->C->D->A
        [0, w2, 0, -w4, w5, 0],  # Loop 2: B->C->D->B
        [w1, -w2, 0, 0, 0, rb],  # Battery: B->A->C->B
    ]
    return solve_linear_frac(a, [0, 0, 0, e1, e2, e])


def main():
    # Regime 1: Faraday induction
    r1, r2, dphi = Fraction(100), Fraction(900), Fraction(1)
    i_loop = dphi / (r1 + r2)
    v1, v2 = i_loop * r1, -i_loop * r2
    print(f"[R1.1] ideal: I={i_loop} A, V1={v1} V, V2={v2} V, V1-V2={v1 - v2} V")

    rv = Fraction(10_000_000)
    r1e, r2e = (r1 * rv) / (r1 + rv), (r2 * rv) / (r2 + rv)
    ir = dphi / (r1e + r2e)
    print(f"[R1.1] RV=10MOhm: V1={float(ir * r1e):.9f} V, V2={float(-ir * r2e):.9f} V, V1-V2={ir * (r1e + r2e)} V")

    for eps in (0.01, 0.10, 0.50):
        f_hz = eps * 2.0 / (2.0 * math.pi * 100e-9 * 1.0)
        print(f"[R1.2] eps={eps*100:.0f}%: f_KVL={f_hz/1e3:.4f} kHz")

    bal = solve_bridge(10, 20, 15, 30, 5)
    unb = solve_bridge(10, 21, 15, 30, 5)
    bal_f = solve_bridge(10, 20, 15, 30, 5, e1=1)
    u_flux = solve_bridge(10, 21, 15, 30, 5, e=0, e1=1)
    e1_null = -unb[4] / u_flux[4]
    fn = solve_bridge(10, 21, 15, 30, 5, e1=e1_null)
    d_fn = math.lcm(*(x.denominator for x in fn))
    sc_fn = [int(x * d_fn) for x in fn]
    print(f"[R1.3] bal_E1=1V: I5={bal_f[4]} A; false-null E1={e1_null} V ({float(e1_null)*1e3:.3f} mV), D={d_fn}, scaled={sc_fn}")
    i1, i2, i3, i4, i5, ib = sc_fn
    print(f"[R1.3] KCL={(i1+i2-i5, i3+i4+i5, ib-i1-i3, ib+i2+i4)}, L1={i1*10+i5*5-i3*15}, L2={i2*21+i5*5-i4*30}, Bat={i1*10-i2*21+ib*1-2*d_fn}")
    for f_hz in (50.0, 1e5):
        b_t = abs(float(e1_null)) / (2.0 * math.pi * f_hz * 0.01)
        print(f"[R1.3] stray B ({f_hz:.0f} Hz, 100 cm^2): {b_t*1e6:.3f} uT")

    # Regime 2: Maxwell displacement current
    for r_ohm, c_f in ((1e3, 1e-12), (10e3, 10e-12), (100e3, 10e-12)):
        tau = r_ohm * c_f
        vals = [round((d / math.sqrt(1.0 - d * d)) / (2.0 * math.pi * tau) / 1e3, 2)
                for d in (0.01, 0.10, 0.50, math.sqrt(0.5))]
        print(f"[R2.1] R={r_ohm:.0f} Ohm, Cp={c_f*1e12:.0f} pF: f(1%,10%,50%,70.71%)={vals} kHz")

    cp = 10e-12
    g1, g2, g3, g4, g5, gb = 1 / 10e3, 1 / 20e3, 1 / 15e3, 1 / 30e3, 1 / 5e3, 1 / 1e3
    for f_hz in (1e3, 1e5, 1e6):
        w = 2.0 * math.pi * f_hz
        mat = [
            [complex(g1 + g3 + gb), complex(-g1), complex(-g3), complex(2.0 * gb)],
            [complex(-g1), complex(g1 + g2 + g5, w * cp), complex(-g5), 0j],
            [complex(-g3), complex(-g5), complex(g3 + g4 + g5), 0j],
        ]
        for col in range(3):
            piv = mat[col][col]
            mat[col] = [v / piv for v in mat[col]]
            for row in range(3):
                if row != col:
                    fac = mat[row][col]
                    mat[row] = [a - fac * b for a, b in zip(mat[row], mat[col])]
        va, vc, vd = mat[0][3], mat[1][3], mat[2][3]
        i1_c, i2_c, i5_c = (va - vc) * g1, -vc * g2, (vc - vd) * g5
        kcl_c = i1_c + i2_c - i5_c
        print(f"[R2.2] f={f_hz:.0f} Hz: |I5|={abs(i5_c)*1e6:.4f} uA, |Idisp|/|I1|={abs(kcl_c)/abs(i1_c)*100:.4f}%")

    # Regime 3: Lossless transmission line
    z0, rs, vs = 50.0, 50.0, 2.0
    for ratio in (0.01, 0.10, 0.125, 0.25):
        bl = 2.0 * math.pi * ratio
        vl = vs / (math.cos(bl) + 1j * (rs / z0) * math.sin(bl))
        v0 = vl * math.cos(bl)
        i0 = 1j * (vl / z0) * math.sin(bl)
        print(f"[R3.1] open stub L/lam={ratio}: |I0|={abs(i0)*1e3:.3f} mA, |V0|={abs(v0):.4f} V, |VL|={abs(vl):.4f} V, wire_err={abs(v0-vl)/abs(vl)*100:.2f}%")
    print(f"[R3.1] shorted lam/4: |I0|=0, |IL|={abs(vs / (1j * z0))*1e3:.3f} mA, |V0|={vs:.4f} V, |VL|=0")
    for ratio in (0.01, 0.10, 1.0 / 6.0, 0.25, 0.50):
        print(f"[R3.2] matched L/lam={ratio:.6f}: err={2.0*abs(math.sin(math.pi*ratio))*100:.3f}% (phasor={abs(1.0-cmath.exp(-1j*2*math.pi*ratio))*100:.3f}%)")
    for eps in (0.01, 0.10, 0.50):
        ratio = math.asin(eps / 2.0) / math.pi
        print(f"[R3.2] FR-4 10cm eps={eps*100:.0f}%: L/lam={ratio:.6f}, f={ratio*1.5e8/0.10/1e6:.3f} MHz")

    # Regime 4: kernel/kirchhoff integer arithmetic & Shockley diode
    print(f"[K1] sym={15000*50000 - (-15000)*50000 + 30000*50000} (i32_max={I32_MAX})")
    print(f"[K1] rb5={16383*65535 - (-16383)*65535 + 32766*5}, rb6={16383*65535 - (-16383)*65535 + 32766*6}, neg_rb2={(-16384)*65535 - 16384*65535 + (-32768)*2} (i32_min={I32_MIN})")
    for w in ((101, 203, 151, 307, 53), (1001, 2003, 1501, 3007, 503)):
        sol = solve_bridge(*w)
        denom = math.lcm(*(x.denominator for x in sol))
        sc = [int(x * denom) for x in sol]
        over = sum(1 for v in sc if not (I16_MIN <= v <= I16_MAX))
        print(f"[K2] w={w}: D={denom}, max|i|={max(abs(v) for v in sc)}, over_i16={over}/6, emf*D={2*denom}")
    print(f"[K2] 3203 prime={all(3203 % k != 0 for k in range(2, math.isqrt(3203) + 1))}")
    for exp in range(1, 6):
        q = [round(float(x) * (10 ** exp)) for x in unb]
        i1, i2, i3, i4, i5, ib = q
        print(f"[K2] S=10^{exp}: q={q}, KCL={(i1+i2-i5, i3+i4+i5, ib-i1-i3)}, L1={i1*10+i5*5-i3*15}, L2={i2*21+i5*5-i4*30}")
    print(f"[K3] shorted (0,20,0,21,5) rb=1 emf=461: KCL={(21-21-0, 20-20+0, 41-21-20)}, L1={0}, L2={-21*20+0+20*21}, Bat={0+21*20+41-461}")

    def diode_pt(e_v, r_ohm=100.0, i_sat=1e-12, n_vt=0.05):
        v = 0.8
        for _ in range(100):
            ex = math.exp(v / n_vt)
            f = v + r_ohm * i_sat * (ex - 1.0) - e_v
            df = 1.0 + r_ohm * (i_sat / n_vt) * ex
            v -= f / df
        return v, i_sat * (math.exp(v / n_vt) - 1.0)

    v2, i2 = diode_pt(2.0)
    wd = v2 / i2
    v4, i4 = diode_pt(4.0)
    res4 = i4 * (100.0 + wd) - 4.0
    print(f"[K4] E=2V: VD={v2:.6f} V, I={i2*1e3:.6f} mA, wD={wd:.4f} Ohm; E=4V: VD={v4:.6f} V, I={i4*1e3:.6f} mA, res={res4:.4f} V ({res4/4.0*100:.2f}%)")
    print(f"[K5] exact_max={I16_MAX*U16_MAX}, sym_upper={(-I16_MIN)*U16_MAX}, slack={U16_MAX}")


if __name__ == "__main__":
    main()
