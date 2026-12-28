#!/usr/bin/env python3
"""Summarise the classical MD runs of anharm.py (md-*.json) and the quench log (quench-log.txt).

  md_summary.py DIR

Per structure and temperature: mean excess potential energy U_anh = <U> - E0 - (3N-6)RT/2 over seeds, with the standard
error from the spread between seeds. Lowest-order classical anharmonic free energy from d(A/T)/dT = -U/T^2 with
U_anh(T) = a T^2 + b T^3 fitted through 100 and 150 K: A_anh(T) = -a T^2 - b T^3 / 2. Energies kJ/mol. Needs only numpy.
"""
import json, re, sys
from pathlib import Path
import numpy as np

ICE, FREE = "new150-tip4p", "tip4p-n150-noice-seed1"


def main():
    d = Path(sys.argv[1])
    runs = [json.loads(p.read_text()) for p in sorted(d.glob("md-*.json"))]
    tab = {}
    print("runs: file T seed excess +- block_err  hbonds(sampled every 1 ps)")
    for r in sorted(runs, key=lambda r: (r["file"], r["T"], r["seed"])):
        tab.setdefault((r["file"], r["T"]), []).append(r["excess"])
        print(f"  {r['file']:24s} {r['T']:5.0f} {r['seed']}  {r['excess']:7.2f} +- {r['excess_err']:4.2f}  {min(r['hb'])}-{max(r['hb'])}")
    mean = {}
    print("\nmean over seeds (SE from seed spread):")
    for k, v in sorted(tab.items()):
        v = np.array(v)
        mean[k] = (v.mean(), v.std(ddof=1) / np.sqrt(len(v)))
        print(f"  {k[0]:24s} {k[1]:5.0f}  n={len(v)}  U_anh = {mean[k][0]:6.2f} +- {mean[k][1]:4.2f}")
    print("\nice - ice-free:")
    coef = {}
    for f in (ICE, FREE):
        u1, u2 = mean[(f, 100.0)][0], mean[(f, 150.0)][0]
        b = (u2 / 150 ** 2 - u1 / 100 ** 2) / 50
        coef[f] = (u1 / 100 ** 2 - b * 100, b)
    for T in (100.0, 150.0):
        du = mean[(ICE, T)][0] - mean[(FREE, T)][0]
        se = np.hypot(mean[(ICE, T)][1], mean[(FREE, T)][1])
        a_anh = {f: -coef[f][0] * T ** 2 - coef[f][1] * T ** 3 / 2 for f in coef}
        print(f"  T={T:.0f}  dU_anh = {du:6.2f} +- {se:4.2f}   A_anh(ice)={a_anh[ICE]:6.2f}  A_anh(free)={a_anh[FREE]:6.2f}"
              f"  dA_anh = {a_anh[ICE] - a_anh[FREE]:+6.2f}   (lowest order -dU_anh = {-du:+6.2f})")
    q = d / "quench-log.txt"
    if q.exists():
        print("\nquenched MD frames (mbpol.py relax, tolerance 0.05): E (largest ice group, ice core)")
        for f in (ICE, FREE):
            es = []
            for line in q.read_text().splitlines():
                m = re.match(r".*/(\S+)-md(\d+)(-s\d)?-(\S+)\.xyz: .*E = (\S+) kJ/mol.*largest group (\d+)\s+ice core: (\w+)", line)
                if m and m.group(1) == f:
                    es.append((int(m.group(2)), float(m.group(5)), int(m.group(6)), m.group(7)))
            for T in (100, 150):
                sel = sorted((e[1], e[2], e[3]) for e in es if e[0] == T)
                print(f"  {f:24s} {T} K  {len(sel)} frames:  " + ", ".join(f"{e:.4f} ({g},{c})" for e, g, c in sel))
            print(f"  {f:24s} lowest quenched {min(e[1] for e in es):.4f}")


if __name__ == "__main__":
    main()
