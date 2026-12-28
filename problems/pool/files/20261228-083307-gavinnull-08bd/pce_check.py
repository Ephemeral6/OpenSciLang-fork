"""PCE = Voc*Jsc*FF/P_in recomputation for the four (Voc, Jsc, FF, PCE) sets quoted in
Materials 2018, 11(6), 1008, Section 4.1 (values transcribed from the MDPI HTML text).
Assumption: P_in = 100 mW/cm^2 (AM1.5G). Rounding interval of a quoted value = +/- half a unit
in its last printed digit. Exact decimal arithmetic; no external dependencies."""
from decimal import Decimal as D, getcontext

getcontext().prec = 40
P_IN = D("100")  # mW/cm^2

# ref, Voc [V], Jsc [mA/cm^2], FF [%], reported PCE [%]
SETS = [
    ("[47] SCAPS sim", "1.0413", "25.67", "78.14", "24.82"),
    ("[32] experiment", "0.61", "21.2", "64.6", "8.12"),
    ("[51] experiment", "0.525", "24.1", "71", "9.0"),  # FF printed as 0.71
    ("[52] SCAPS sim", "0.85", "32.26", "74.02", "20.23"),
]


def half_ulp(s):
    d = D(s)
    return D(1).scaleb(d.as_tuple().exponent) / 2


def pce(v, j, ff):
    # V * mA/cm^2 = mW/cm^2 ; FF in %, result in %
    return v * j * (ff / 100) / P_IN * 100


def main():
    hdr = f"{'set':16s} {'point PCE %':>12s} {'pred interval %':>22s} {'reported interval %':>22s} {'rel.dev %':>9s} {'overlap':>7s}"
    print(hdr)
    for name, v, j, ff, rep in SETS:
        # FF for [51] printed as 0.71 -> half ulp 0.005 in fraction = 0.5 in %
        ff_h = D("0.5") if name.startswith("[51]") else half_ulp(ff)
        vv, jj, ffv, r = D(v), D(j), D(ff), D(rep)
        p = pce(vv, jj, ffv)
        lo = pce(vv - half_ulp(v), jj - half_ulp(j), ffv - ff_h)
        hi = pce(vv + half_ulp(v), jj + half_ulp(j), ffv + ff_h)
        rlo, rhi = r - half_ulp(rep), r + half_ulp(rep)
        ok = not (hi < rlo or lo > rhi)
        dev = (r - p) / p * 100
        print(f"{name:16s} {float(p):12.4f} [{float(lo):9.4f},{float(hi):9.4f}] "
              f"[{float(rlo):9.4f},{float(rhi):9.4f}] {float(dev):9.2f} {'yes' if ok else 'NO':>7s}")
    # controls
    print("positive control: 1.0 V * 20 mA/cm2 * 80% / 100 mW/cm2 =", float(pce(D(1), D(20), D(80))), "% (expect 16)")
    # what P_in would make [47] and [32] exact
    for name, v, j, ff, rep in SETS[:2]:
        pin = D(v) * D(j) * D(ff) / 100 / D(rep) * 100
        print(f"P_in that reproduces {name} exactly: {float(pin):.3f} mW/cm2")


if __name__ == "__main__":
    main()
