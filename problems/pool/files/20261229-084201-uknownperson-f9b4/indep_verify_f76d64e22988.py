#!/usr/bin/env python3
"""Independent verification for pool/legacy-f76d64e22988 (series-model/series-domain).

Checks:
  [A] Exact 256x256 u8 pair bounds (max=510, u8-overflow count=32640, u16-overflow=0).
  [B] F1 shunt example (12 + 18||18 = 21 ohm / 42 V vs 30 ohm / 60 V), plus
      [0..15]^2 x [1..15] (3840 triples: 3600 mismatch, 240 match all with r2=0).
  [C] Rounding modes using exact Decimal: (0.5, 0.5) -> 0/2/1, (2.5, 2.5) -> 4,
      (0.4, 0.4) -> 0, (0.9, 0.9) floor truncation error 1.8.
  [D] Zero-resistance inverse non-uniqueness & circuit upper bound 255*510 = 130050.
  [E] Read-only check of OpenStax §10.2 & anthropics/rattle@3237c149 cited lines.
"""

from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP, ROUND_FLOOR
from fractions import Fraction
import subprocess
import urllib.request
import ssl
import re
import html


def gh_raw(path: str) -> str:
    r = subprocess.run(
        ["gh", "api", "-H", "Accept: application/vnd.github.raw", path],
        capture_output=True, text=True, encoding="utf-8", check=True,
    )
    return r.stdout


def main() -> None:
    print("[A] u8 x u8 widened addition bounds")
    n_pairs = 256 * 256
    # Closed-form count of a + b > 255 for a, b in [0..255]:
    # For each a in 1..255, b ranges from 256-a to 255 -> a values => 255*256/2 = 32640
    ov8_closed = 255 * 256 // 2
    ov8_loop = sum(1 for a in range(256) for b in range(256) if a + b > 255)
    ov16_loop = sum(1 for a in range(256) for b in range(256) if a + b > 65535)
    max_s = 255 + 255
    assert ov8_closed == ov8_loop == 32640 and ov16_loop == 0 and max_s == 510
    print(f"  pairs={n_pairs}, max_sum={max_s}, over_u8={ov8_loop} (closed={ov8_closed}), over_u16={ov16_loop}")

    print("\n[B] F1 shunt example & 3840-triple scan")
    r_true = Fraction(12) + Fraction(18 * 18, 18 + 18)
    v_true = 2 * r_true
    assert (r_true, v_true, 12 + 18, 2 * (12 + 18)) == (Fraction(21), Fraction(42), 30, 60)
    print(f"  F1 (i=2, r1=12, r2=18, r3=18): true={r_true} ohm / {v_true} V vs series=30 ohm / 60 V")
    mismatch = match = match_r2_zero = 0
    for r1 in range(16):
        for r2 in range(16):
            for r3 in range(1, 16):
                lhs = Fraction(r1) + Fraction(r2 * r3, r2 + r3)
                rhs = Fraction(r1 + r2)
                if lhs == rhs:
                    match += 1
                    if r2 == 0:
                        match_r2_zero += 1
                else:
                    mismatch += 1
    assert (mismatch + match, mismatch, match, match_r2_zero) == (3840, 3600, 240, 240)
    print(f"  scan [0..15]^2 x [1..15]: total={mismatch+match}, mismatch={mismatch}, match={match}, match_with_r2==0={match_r2_zero}")

    print("\n[C] Rounding modes (exact Decimal)")
    q = lambda x, mode: int(Decimal(x).to_integral_value(rounding=mode))
    he_05 = q("0.5", ROUND_HALF_EVEN) + q("0.5", ROUND_HALF_EVEN)
    hu_05 = q("0.5", ROUND_HALF_UP) + q("0.5", ROUND_HALF_UP)
    sf_05 = q(str(Decimal("0.5") + Decimal("0.5")), ROUND_HALF_EVEN)
    he_25 = q("2.5", ROUND_HALF_EVEN) + q("2.5", ROUND_HALF_EVEN)
    hu_04 = q("0.4", ROUND_HALF_UP) + q("0.4", ROUND_HALF_UP)
    fl_09 = q("0.9", ROUND_FLOOR) + q("0.9", ROUND_FLOOR)
    assert (he_05, hu_05, sf_05, he_25, hu_04, fl_09) == (0, 2, 1, 4, 0, 0)
    print(f"  0.5+0.5: HALF_EVEN={he_05}, HALF_UP={hu_05}, sum_first={sf_05}")
    print(f"  2.5+2.5 HALF_EVEN={he_25} (err={he_25-5}), 0.4+0.4 HALF_UP={hu_04}, 0.9+0.9 FLOOR={fl_09} (err={fl_09-1.8:.1f})")

    print("\n[D] Zero-resistance inverse & circuit upper bound")
    assert 0 * 0 == 0 and 1 * 0 == 0
    assert 255 * 510 == 130050 <= (1 << 32) - 1
    print(f"  R=0, V=0: both I=0 and I=1 satisfy V=I*R; circuit max=255*510={255*510} <= u32_max")

    print("\n[E] External primary citations check")
    ref = "3237c1496bb7566637d2bacf51c67d8c984d4e56"
    guide = gh_raw(f"repos/anthropics/rattle/contents/rattle/docs/GUIDE.md?ref={ref}").splitlines()
    reference = gh_raw(f"repos/anthropics/rattle/contents/rattle/docs/REFERENCE.md?ref={ref}").splitlines()
    nat = gh_raw(f"repos/anthropics/rattle/contents/antt/lib/native/src/Nat.antt?ref={ref}").splitlines()
    print(f"  GUIDE.md:91: {guide[90].strip()}")
    print(f"  REFERENCE.md:98: {reference[97].strip()}")
    print(f"  REFERENCE.md:188: {reference[187].strip()}")
    print(f"  Nat.antt:668: {nat[667].strip()}")

    url = "https://openstax.org/books/university-physics-volume-2/pages/10-2-resistors-in-series-and-parallel"
    raw = urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"}), timeout=15, context=ssl.create_default_context()).read().decode("utf-8", errors="replace")
    cl = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", raw, flags=re.S | re.I)
    txt = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", cl)))
    for phrase in [
        "Resistors are said to be in series whenever the current flows through the resistors sequentially",
        "only one path for the charges to flow through",
        "less than the smallest of the individual resistances",
        "negligible resistance",
    ]:
        print(f"  OpenStax §10.2 has {phrase[:45]!r}: {phrase.lower() in txt.lower()}")
    print(f"  OpenStax §10.2 word 'ideal' count: {len(re.findall(r'\\bideal\\b', txt, flags=re.I))}")
    print("\nALL ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
