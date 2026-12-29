"""Independent pure-stdlib verification for legacy-d003d73a2e6f (non-Ohmic regimes & circuit_io).

Runs in < 0.5 s using exact analytical/O(N) methods (no multiprocessing, tiny RAM).
"""
from collections import Counter
import cmath
import math


def bisect(f, lo, hi, tol=1e-12, iters=120):
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        raise ValueError('root not bracketed')
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if abs(hi - lo) < tol or fm == 0.0:
            return mid
        if flo * fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


def bessel_ratio_cf(z, depth=200):
    """Computes (z/2) * J0(z) / J1(z) via backward continued fraction."""
    # Standard CF: J_{n}(z)/J_{n-1}(z) = 1 / (2n/z - J_{n+1}/J_n)
    ratio = 0j
    for n in range(depth, 0, -1):
        ratio = 1.0 / (2.0 * n / z - ratio)
    # ratio == J1(z) / J0(z)
    return 0.5 * z / ratio


def main():
    print('=== REGIME 1: TUNGSTEN RADIATIVE-CONVECTIVE ===')
    sigma_sb = 5.670374419e-8
    R0, T0, Ta, gamma, eps = 16.0, 300.0, 300.0, 1.20, 0.32
    rw, L, h = 32.8e-6, 0.9571, 5.0
    A = 2.0 * math.pi * rw * L

    def solve_T(I, h_val=h, A_val=A):
        def g(T):
            return I * I * R0 * (T / T0) ** gamma - eps * sigma_sb * A_val * (T ** 4 - Ta ** 4) - h_val * A_val * (T - Ta)
        return bisect(g, Ta, 8000.0)

    for I in (0.1, 0.25, 0.5, 1.0, 2.0):
        T = solve_T(I)
        R = R0 * (T / T0) ** gamma
        V = I * R
        print(f'  I={I:4.2f} A: T={T:8.3f} K, R={R:8.4f} ohm ({R/R0:6.4f}x), V={V:8.4f} V vs {I*R0:5.1f} V ({100*(V/(I*R0)-1):+.2f}%)')
    for dlt in (0.01, 0.05, 0.10):
        Td = T0 * (1.0 + dlt) ** (1.0 / gamma)
        P_loss = eps * sigma_sb * A * (Td ** 4 - Ta ** 4) + h * A * (Td - Ta)
        Id = math.sqrt(P_loss / (R0 * (1.0 + dlt)))
        print(f'  Threshold {int(dlt*100):2d}%: I={Id*1000:.2f} mA, T={Td:.3f} K')
    T05, T10 = solve_T(0.5, 0.0), solve_T(1.0, 0.0)
    vrat = (1.0 * (T10 / T0) ** gamma) / (0.5 * (T05 / T0) ** gamma)
    print(f'  Rad-dom doubling 0.5->1.0 A: V ratio={vrat:.4f}x, eff exp={math.log(vrat, 2):.5f} vs 13/7={13/7:.5f}')
    Tb = solve_T(0.5, 0.0, 2.0 * math.pi * 20.7e-6 * 0.3812)
    Rb = R0 * (Tb / T0) ** gamma
    print(f'  60W bulb (0.5 A): T={Tb:.2f} K, R={Rb:.3f} ohm, V={0.5*Rb:.3f} V, P={0.25*Rb:.3f} W')

    print('\n=== REGIME 2: NTC THERMISTOR NDR ===')
    R0n, B, Gth = 10.0, 3950.0, 0.12
    def Rn(T): return R0n * math.exp(B * (1.0 / T - 1.0 / T0))
    def In(T): return math.sqrt(Gth * (T - Ta) / Rn(T))
    def Vn(T): return math.sqrt(Gth * (T - Ta) * Rn(T))
    def rdn(T): return Rn(T) * (T * T - B * (T - Ta)) / (T * T + B * (T - Ta))
    Tpk = (B - math.sqrt(B * B - 4.0 * B * Ta)) / 2.0
    print(f'  Turnover: T_peak={Tpk:.4f} K ({Tpk-273.15:.2f} C), I_peak={In(Tpk):.5f} A, V_peak={Vn(Tpk):.5f} V')
    for I in (1.0, 2.0, 3.0):
        T = bisect(lambda t: In(t) - I, Ta + 1e-6, 700.0)
        print(f'  I={I:.0f} A: T={T:.3f} K ({T-273.15:.2f} C), R={Rn(T):.4f} ohm, V={Vn(T):.5f} V, dV/dI={rdn(T):+.5f} ohm')
    T_low = bisect(lambda t: Vn(t) - Vn(bisect(lambda u: In(u) - 2.0, Ta + 1e-6, 700.0)), Ta + 1e-6, Tpk)
    print(f'  Iso-voltage pair at V={Vn(T_low):.6f} V: I_low={In(T_low):.6f} A vs I_high=2.000000 A (ratio={2.0/In(T_low):.4f}x)')

    print('\n=== REGIME 3: COPPER WIRE AC SKIN EFFECT (BESSEL CF) ===')
    mu0 = 4.0 * math.pi * 1e-7
    sigma_cu = 5.80e7
    a_w, l_w = 0.5e-3, 1.0
    R_dc = l_w / (sigma_cu * math.pi * a_w * a_w)
    L_ext = (mu0 * l_w / (2.0 * math.pi)) * (math.log(2.0 * l_w / a_w) - 1.0)
    def z_funcs(f):
        delta = 1.0 / math.sqrt(math.pi * f * mu0 * sigma_cu)
        ka = complex(1.0, -1.0) * (a_w / delta)
        z_int = R_dc * bessel_ratio_cf(ka)
        z_tot = z_int + 1j * (2.0 * math.pi * f * L_ext)
        return delta, a_w / delta, z_int, z_tot
    print(f'  R_dc={R_dc:.6f} ohm, L_ext={L_ext*1e6:.4f} uH')
    for mult in (1.01, 1.10, 2.0, 11.0):
        fz = bisect(lambda lf: abs(z_funcs(10.0 ** lf)[3]) / R_dc - mult, 0.0, 9.0)
        fr = bisect(lambda lf: z_funcs(10.0 ** lf)[2].real / R_dc - mult, 0.0, 9.0)
        print(f'  {mult:4.2f}x: |Z_tot|/R_dc @ {10**fz:10.2f} Hz | R_ac/R_dc @ {10**fr:11.2f} Hz')
    _, ad100, zi100, _ = z_funcs(1e8)
    _, _, zi1m, _ = z_funcs(1e6)
    print(f'  100 MHz: a/delta={ad100:.4f}, R_ac/R_dc={zi100.real/R_dc:.3f}x, ang(Z_int)={math.degrees(cmath.phase(zi100)):.2f} deg')
    print(f'  1 MHz bifilar (R_dc=1 ohm): R_ac={zi1m.real/R_dc:.4f} ohm, |Z_int|={abs(zi1m)/R_dc:.4f} V/A, ang={math.degrees(cmath.phase(zi1m)):.2f} deg')

    print('\n=== REGIME 4: CHILD-LANGMUIR, QUENCH, SEEBECK ===')
    print(f'  CL doubling 2^(2/3)={2**(2/3):.6f}, integer-cube R_cal=10: I=[1,8,27,64] -> CL={[10*round(i**(2/3)) for i in (1,8,27,64)]} vs kernel={[10*i for i in (1,8,27,64)]}')
    print(f'  Quench: 99 A -> 0 V, 100 A -> 200 V; flux-creep n=30 doubling=2^30={2**30:,}x')
    print(f'  Seebeck (V_th=-3 V, R=2 ohm): V(0)=-3 V, V(1)=-1 V vs circuit 0/2 V')

    print('\n=== REGIME 5: EXACT O(256 x 511) POWER-RATING CENSUS & RUNTIME AUDIT ===')
    ways = Counter(r1 + r2 for r1 in range(256) for r2 in range(256))
    assert sum(ways.values()) == 65536
    p_zero = p_025 = p_1 = p_10 = p_100 = p_1k = p_gt1m = 0
    for i in range(256):
        for s, w in ways.items():
            P = i * i * s
            if P == 0: p_zero += w
            elif P <= 0.25: p_025 += w
            if 0 < P <= 1: p_1 += w
            if 0 < P <= 10: p_10 += w
            if 0 < P <= 100: p_100 += w
            if 0 < P <= 1000: p_1k += w
            if P > 1_000_000: p_gt1m += w
    N = 256 ** 3
    print(f'  circuit(u8,u8,u8) N={N:,}: P=0:{p_zero:,}, 0<P<=0.25W:{p_025}, 0<P<=1W:{p_1}, <=10W:{p_10}, <=100W:{p_100}, <=1kW:{p_1k}, >1MW:{p_gt1m:,} ({100*p_gt1m/N:.2f}%), max={255*255*510:,} W')
    v_gt1m = v_gt1g = 0
    for i in range(256):
        i2 = i * i
        if i2 == 0: continue
        # P = i^2 * r > 1e6  <=> r > floor(1e6 / i^2)
        rm = min(65535, 1_000_000 // i2)
        v_gt1m += max(0, 65535 - rm)
        rg = min(65535, 1_000_000_000 // i2)
        v_gt1g += max(0, 65535 - rg)
    print(f'  voltage(u8,u16)   N={N:,}: >1MW:{v_gt1m:,} ({100*v_gt1m/N:.2f}%), >1GW:{v_gt1g:,} ({100*v_gt1g/N:.2f}%), max={255*255*65535:,} W')
    print(f'  voltage u16 unreachable via series(u8,u8): {65536-511:,}/65536 ({100*(65536-511)/65536:.2f}%)')
    print(f'  machine/src/main.rt truncation: circuit(1,1,255)=256, as u8 = {256 & 0xFF}')
    print(f'  circuit_io b"234\\n" -> first 3 bytes (50,51,52) -> {50*(51+52)} V')


if __name__ == '__main__':
    main()
