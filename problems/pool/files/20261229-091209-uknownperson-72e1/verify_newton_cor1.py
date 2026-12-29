"""Independent verification of Newton Principia (Motte 1729) Vol. I, Corollary I."""

import hashlib
import json
import urllib.parse
import urllib.request
from fractions import Fraction

USER_AGENT = "OpenSciLang-Audit/1.0 (https://github.com/ai-native-research/OpenSciLang)"
TIMEOUT = 25


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        assert resp.status == 200, f"Unexpected HTTP status {resp.status} for {url}"
        return resp.read().decode("utf-8")


def intersect_parallelogram_lines(a, b, c):
    """
    Construct D as intersection of:
      Line 1: through B parallel to AC  -> B + s * (C - A)
      Line 2: through C parallel to AB  -> C + t * (B - A)
    Returns exact (dx, dy) as Fractions, or raises ValueError if collinear.
    """
    ax, ay = a
    bx, by = b
    cx, cy = c
    ux, uy = bx - ax, by - ay  # AB
    vx, vy = cx - ax, cy - ay  # AC
    det = vx * (-uy) - vy * (-ux)  # det([v, -u]) = ux*vy - uy*vx
    if det == 0:
        raise ValueError("Collinear displacements: parallel lines do not uniquely intersect")
    rhs_x = cx - bx  # vx - ux
    rhs_y = cy - by  # vy - uy
    # s * v - t * u = v - u  => exact solution is s = 1, t = 1 via Cramer's rule
    s = (rhs_x * (-uy) - rhs_y * (-ux)) / det
    t = (vx * rhs_y - vy * rhs_x) / det
    d1 = (bx + s * vx, by + s * vy)
    d2 = (cx + t * ux, cy + t * uy)
    assert d1 == d2, f"Mismatch between lines: {d1} vs {d2}"
    return d1, s, t


def sq_norm(p, q):
    return (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2


def main() -> None:
    print("=== 1. Motte (1729) English translation, Wikisource DjVu p. 65 (printed p. 21) ===")
    title = "Page:The Mathematical Principles of Natural Philosophy - 1729 - Volume 1.djvu/65"
    url = (
        "https://en.wikisource.org/w/api.php?action=query&prop=revisions"
        "&rvprop=content|ids&rvslots=main&format=json&titles="
        + urllib.parse.quote(title)
    )
    data = json.loads(fetch_text(url))
    page = next(iter(data["query"]["pages"].values()))
    rev = page["revisions"][0]
    text = rev["slots"]["main"]["*"]
    clean = text.replace("{{ls}}", "s").replace("''", "")
    sha = hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]
    print(f"Page: {page['title']} | revid={rev['revid']} | sha256_16={sha} | len={len(text)}")
    print("  Printed page number 21 check:", "|21}}" in text)
    print("  Contains Corollary I heading:", "Corollary I." in text)
    print("  Contains Pl. I. Fig. I. reference:", "(Pl. I. Fig. I.)" in text)
    print("  Contains 'in the same time':", "in the same time" in clean)
    print("  Contains 'in a given time':", "in a given time" in clean)
    print("  Contains force M -> A to B:", "force M impressed apart in the place A" in clean and "from A to B" in clean)
    print("  Contains force N -> A to C:", "force N impressed apart in the same place" in clean and "from A to C" in clean)
    print("  Contains 'complete the parallelogram ABCD' & diagonal A to D:",
          "complete the parallelogram ABCD" in clean and "diagonal from A to D" in clean)
    print("  Contains parallel-line proof (AC || BD, meeting lines BD and CD at D):",
          "line AC, parallel to BD" in clean and "somewhere in the line BD" in clean and "somewhere in the line CD" in clean)
    print("  Contains Law I & Law II citations:", "by the second law" in clean and "by Law I." in clean)
    print("  Contains Law III immediately preceding (via p. 64/65 continuation):", "This law takes place also in Attractions" in clean)

    print("\n=== 2. Exact rational parallelogram reconstruction ===")
    A = (Fraction(0), Fraction(0))

    # Positive control 1: orthogonal 1 s case from record
    B1 = (Fraction(3), Fraction(0))  # 3 m east in 1 s
    C1 = (Fraction(0), Fraction(4))  # 4 m north in 1 s
    D1, s1, t1 = intersect_parallelogram_lines(A, B1, C1)
    ab1_sq = sq_norm(A, B1)
    ac1_sq = sq_norm(A, C1)
    ad1_sq = sq_norm(A, D1)
    vec_sum1 = (B1[0] + C1[0], B1[1] + C1[1])
    print(f"  Positive control 1 (orthogonal, dt=1 s): B={tuple(map(str, B1))} m, C={tuple(map(str, C1))} m")
    print(f"    Line params: s={s1}, t={t1} | D={tuple(map(str, D1))} m | B+C={tuple(map(str, vec_sum1))} m")
    print(f"    |AB|^2={ab1_sq}, |AC|^2={ac1_sq}, |AD|^2={ad1_sq} m^2 (5^2={Fraction(25)})")
    assert D1 == (Fraction(3), Fraction(4)) and D1 == vec_sum1 and ad1_sq == Fraction(25)

    # Positive control 2: oblique case (Pythagorean sum fails, parallelogram diagonal holds)
    B2 = (Fraction(3), Fraction(1))
    C2 = (Fraction(1), Fraction(4))
    D2, s2, t2 = intersect_parallelogram_lines(A, B2, C2)
    ab2_sq = sq_norm(A, B2)
    ac2_sq = sq_norm(A, C2)
    ad2_sq = sq_norm(A, D2)
    dot2 = (B2[0] - A[0]) * (C2[0] - A[0]) + (B2[1] - A[1]) * (C2[1] - A[1])
    law_of_cos = ab2_sq + ac2_sq + 2 * dot2
    print(f"  Positive control 2 (oblique): B=(3,1) m, C=(1,4) m -> D=({D2[0]},{D2[1]}) m")
    print(f"    |AB|^2+{('|AC|^2')}={ab2_sq+ac2_sq}, |AD|^2={ad2_sq}, 2*(AB·AC)={2*dot2}, |AB|^2+|AC|^2+2(AB·AC)={law_of_cos}")
    assert D2 == (Fraction(4), Fraction(5)) and ad2_sq == law_of_cos and ad2_sq != ab2_sq + ac2_sq

    # Positive control 3: deterministic grid of 200 non-collinear rational pairs (including oblique & negative coords)
    tested = 0
    for ux in range(-8, 9):
        for uy in range(-8, 9):
            if ux == 0 and uy == 0:
                continue
            vx = (ux * 2 + 3) % 7 - 3
            vy = (uy * 3 + 1) % 7 - 3
            if ux * vy - uy * vx == 0:
                continue
            a = (Fraction(ux, 3), Fraction(uy, 5))
            b = (a[0] + Fraction(ux, 2), a[1] + Fraction(uy, 2))
            c = (a[0] + Fraction(vx, 4), a[1] + Fraction(vy, 4))
            d, s, t = intersect_parallelogram_lines(a, b, c)
            assert s == 1 and t == 1
            assert d == (b[0] + c[0] - a[0], b[1] + c[1] - a[1])
            tested += 1
            if tested == 200:
                break
        if tested == 200:
            break
    print(f"  Positive control 3 (oblique rational grid): {tested} non-collinear cases matched D = B + C - A exactly")
    assert tested == 200

    # Negative control 1: unequal time intervals (3 m east in 1 s, 4 m north in 2 s)
    t_east = Fraction(1)
    t_north_raw = Fraction(2)
    t_common = Fraction(1)
    north_rescaled = Fraction(4) * (t_common / t_north_raw)
    C_rescaled = (Fraction(0), north_rescaled)
    D_rescaled, _, _ = intersect_parallelogram_lines(A, B1, C_rescaled)
    ad_rescaled_sq = sq_norm(A, D_rescaled)
    print(f"  Negative control 1 (unequal time intervals: dt_east={t_east} s, dt_north={t_north_raw} s):")
    print(f"    Raw wrong |AD|^2={ad1_sq} m^2; rescaled to dt={t_common} s -> C'=(0,{north_rescaled}) m, D'=({D_rescaled[0]},{D_rescaled[1]}) m, |AD'|^2={ad_rescaled_sq} m^2")
    assert ad_rescaled_sq == Fraction(13) and ad_rescaled_sq != ad1_sq

    # Negative control 2: collinear degenerate vectors
    try:
        intersect_parallelogram_lines(A, (Fraction(2), Fraction(4)), (Fraction(1), Fraction(2)))
        raise AssertionError("Expected ValueError for collinear displacements")
    except ValueError:
        print("  Negative control 2 (collinear B=(2,4), C=(1,2)): raises ValueError (no unique intersection)")

    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
