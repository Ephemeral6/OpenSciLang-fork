"""Independent single-threaded stdlib verifier for zero-busbar parallel regimes
and kernel/parallel/ arithmetic metrics (legacy-bfd5a06ebd17).
"""
from fractions import Fraction as F
import math
import struct


def f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


def main():
    print("== 1. AC ANTIRESONANCE ==")
    for R, X in ((3, 4), (5, 12), (1, 10), (1, 100)):
        z = F(R * R + X * X, 2 * R)
        mod = math.hypot(R, X)
        h = mod / 2.0
        print(f"{R}+/-{X}j: |Z|={mod:.4f} H={h:.4f} Z_par={z} ({float(z):.4f}) Z/H={float(z)/h:.4f}x Z/min={float(z)/mod:.4f}x")
    za1, za2 = complex(1, 10), complex(0, -10.1)
    zap = za1 * za2 / (za1 + za2)
    print(f"Asym RLC: Z_par={zap.real:.4f} |I1|/I={abs(zap/za1):.4f} |I2|/I={abs(zap/za2):.4f}")

    print("== 2. NTC & PTC ==")
    B, R0, T0, Ta, Gth, Cth = 3000.0, 100.0, 300.0, 300.0, 0.05, 0.5
    Tpk = 0.5 * (B - math.sqrt(B * B - 4 * B * Ta))
    Rntc = lambda T: R0 * math.exp(B * (1.0 / T - 1.0 / T0))
    Icr = 2.0 * math.sqrt(Gth * (Tpk - Ta) / Rntc(Tpk))
    print(f"T_peak={Tpk:.4f}K R={Rntc(Tpk):.4f} I_crit={Icr:.6f}A")
    for It in (0.40, 1.00, 1.20):
        lo, hi = Ta, 4000.0
        for _ in range(100):
            m = 0.5 * (lo + hi)
            if (0.5 * It) ** 2 * Rntc(m) > Gth * (m - Ta):
                lo = m
            else:
                hi = m
        Ts = 0.5 * (lo + hi)
        Vs = 0.5 * It * Rntc(Ts)
        ls = -(Gth / Cth) * (1.0 + B * (Ts - Ta) / (Ts * Ts))
        la = (Gth / Cth) * (B * (Ts - Ta) / (Ts * Ts) - 1.0)
        def rhs(T1, T2):
            r1, r2 = Rntc(T1), Rntc(T2)
            V = It * r1 * r2 / (r1 + r2)
            return (V * V / r1 - Gth * (T1 - Ta)) / Cth, (V * V / r2 - Gth * (T2 - Ta)) / Cth
        T1, T2, dt = Ts + 1e-4, Ts - 1e-4, 0.1
        for _ in range(10000):
            k1 = rhs(T1, T2)
            k2 = rhs(T1 + 0.5 * dt * k1[0], T2 + 0.5 * dt * k1[1])
            k3 = rhs(T1 + 0.5 * dt * k2[0], T2 + 0.5 * dt * k2[1])
            k4 = rhs(T1 + dt * k3[0], T2 + dt * k3[1])
            T1 += dt / 6.0 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            T2 += dt / 6.0 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        r1f, r2f = Rntc(T1), Rntc(T2)
        Vf = It * r1f * r2f / (r1f + r2f)
        I1f, I2f = Vf / r1f, Vf / r2f
        print(f"I={It:.2f}: lam=({ls:+.6f},{la:+.6f}) Vf={Vf:.4f}({(Vf/Vs-1)*100:+.2f}%) share={I1f/It*100:.2f}%/{I2f/It*100:.2f}% ({I1f/I2f:.2f}:1)")
    print(f"PTC hot Rp={F(30,7)*F(45,7)/(F(30,7)+F(45,7))} vs {F(15,8)} I1/I2={F(45,7)/F(30,7)}")

    print("== 3. COUPLED INDUCTORS, MILLMAN, ZENER ==")
    for L1, L2, M in ((F(4), F(1), F(1)), (F(4), F(1), F(3, 2)), (F(4), F(1), F(2)), (F(4), F(4), F(2))):
        det = L1 * L2 - M * M
        da, do = L1 + L2 - 2 * M, L1 + L2 + 2 * M
        print(f"({L1},{L2},M={M}): aid={det/da} (s1={(L2-M)/da},s2={(L1-M)/da}) opp={det/do}")
    print(f"Millman Voc={(F(12,2)+F(6,4))/(F(1,2)+F(1,4))} Icirc={F(12-6,2+4)} Pint=6W; Zener sec={F(9,6)} diff={F(3,4)}")

    print("== 4. ROUNDING & IEEE-754 ==")
    pf = lambda a, b: 0 if (a == 0 or b == 0) else (a * b) // (a + b)
    pru = lambda a, b: 0 if (a == 0 or b == 0) else (2 * a * b + a + b) // (2 * (a + b))
    def pre(a, b):
        if a == 0 or b == 0:
            return 0
        q, r = divmod(a * b, a + b)
        return q + 1 if 2 * r > a + b else (q if 2 * r < a + b else q + (q & 1))
    for nm, fn, lo in (("floor", pf, 1), ("floor2", pf, 2), ("floor3", pf, 3), ("half_up", pru, 1), ("half_even", pre, 1)):
        tbl = [[fn(i, j) for j in range(65)] for i in range(65)]
        fl, fst = 0, None
        for a in range(lo, 65):
            ra = tbl[a]
            for b in range(lo, 65):
                rab, rb = tbl[ra[b]], tbl[b]
                for c in range(lo, 65):
                    if rab[c] != ra[rb[c]]:
                        fl += 1
                        if fst is None:
                            fst = (a, b, c, rab[c], ra[rb[c]])
        print(f"{nm}: {fl}/{(65-lo)**3} ({fl/(65-lo)**3*100:.2f}%) first={fst}")
    for R, N in ((16, 8), (64, 16), (100, 16)):
        acc = R
        for _ in range(N - 1):
            acc = pf(acc, R)
        cur = [R] * N
        while len(cur) > 1:
            cur = [pf(cur[i], cur[i + 1]) for i in range(0, len(cur), 2)]
        print(f"{N}x{R}: exact={F(R,N)} tree={cur[0]} left={acc}")
    inv64 = lambda a, b: 1.0 / (1.0 / a + 1.0 / b)
    mul64 = lambda a, b: (a * b) / (a + b)
    inv32 = lambda a, b: f32(1.0 / f32(f32(1.0 / f32(a)) + f32(1.0 / f32(b))))
    mul32 = lambda a, b: f32(f32(f32(a) * f32(b)) / f32(f32(a) + f32(b)))
    ic = i64 = i32 = d64 = d32 = am64 = am32 = 0
    for a in range(1, 256):
        am64 += 4.0 * inv64(a, a) != 2.0 * a
        am32 += f32(4.0 * inv32(a, a)) != f32(2.0 * a)
        for b in range(1, 256):
            d64 += inv64(a, b) != mul64(a, b)
            d32 += inv32(a, b) != mul32(a, b)
            if (a * b) % (a + b) == 0:
                ic += 1
                ex = (a * b) // (a + b)
                i64 += inv64(a, b) != ex
                i32 += inv32(a, b) != ex
    print(f"IEEE pairs: ic={ic} i64={i64} i32={i32} d64={d64} d32={d32} am64={am64} am32={am32}")
    for nm, fn in (("inv64", inv64), ("mul64", mul64), ("inv32", inv32), ("mul32", mul32)):
        t = [[fn(i, j) if (i and j) else 0.0 for j in range(65)] for i in range(65)]
        fl, fst = 0, None
        for a in range(1, 65):
            for b in range(1, 65):
                ab = t[a][b]
                for c in range(1, 65):
                    if fn(ab, c) != fn(a, t[b][c]):
                        fl += 1
                        if fst is None:
                            fst = (a, b, c)
        print(f"IEEE3 {nm}: {fl}/262144 ({fl/262144*100:.2f}%) first={fst}")

    print("== 5. GCD & CHAINING ==")
    un2 = mg2 = 0
    raw, red = set(), set()
    for a in range(1, 256):
        for b in range(1, 256):
            g = math.gcd(a * b, a + b)
            un2 += g > 1
            mg2 = max(mg2, g)
            raw.add((a * b, a + b))
            red.add((a * b // g, (a + b) // g))
    un3 = mg3 = 0
    for a in range(1, 65):
        for b in range(1, 65):
            ab = a * b
            for c in range(1, 65):
                g = math.gcd(ab * c, ab + (a + b) * c)
                un3 += g > 1
                mg3 = max(mg3, g)
    print(f"2-br unred={un2}/65025 max_gcd={mg2} aliases={len(raw)-len(red)} | 3-br unred={un3}/262144 max_gcd={mg3}")
    for R in (2, 10, 255, 65535):
        n, d, o16, o32, o64 = R, 1, None, None, None
        for k in range(2, 70):
            n, d = n * R, n + d * R
            o16 = o16 or (k if n > 65535 else None)
            o32 = o32 or (k if n > (1 << 32) - 1 else None)
            if n > (1 << 64) - 1:
                o64 = k
                break
        print(f"chain R={R}: u16@{o16} u32@{o32} u64@{o64}")


if __name__ == "__main__":
    main()
