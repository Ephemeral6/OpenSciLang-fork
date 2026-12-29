"""Independent verification of 8-bit wrapping series-resistance sum (legacy-6af9a1304bda)."""

import hashlib
import re
import urllib.request

USER_AGENT = "OpenSciLang-Audit/1.0 (https://github.com/ai-native-research/OpenSciLang)"
TIMEOUT = 25


def fetch_text(url: str) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        assert resp.status == 200, f"Unexpected HTTP status {resp.status} for {url}"
        return resp.read().decode("utf-8", errors="replace")


def strip_tags(s: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def ideal_drop(i: int, r1: int, r2: int) -> int:
    return i * (r1 + r2)


def wrapped_u8_sum_then_widen(i: int, r1: int, r2: int) -> int:
    s8 = (r1 + r2) & 0xFF
    return i * s8


def widen_u16_before_sum(i: int, r1: int, r2: int) -> int:
    # Exact product after widening u8 resistances to u16 before addition
    s16 = (r1 & 0xFFFF) + (r2 & 0xFFFF)
    assert s16 <= 0xFFFF, f"u16 sum overflow for r1={r1}, r2={r2}"
    return i * s16


def widen_u16_sum_and_u16_mul(i: int, r1: int, r2: int) -> int:
    s16 = ((r1 & 0xFFFF) + (r2 & 0xFFFF)) & 0xFFFF
    return ((i & 0xFFFF) * s16) & 0xFFFF


def first_lex_mismatch(i_start: int, r1_start: int, r2_start: int, max_i: int = 255):
    for i in range(i_start, max_i + 1):
        for r1 in range(r1_start, 256):
            for r2 in range(r2_start, 256):
                if ideal_drop(i, r1, r2) != wrapped_u8_sum_then_widen(i, r1, r2):
                    return (i, r1, r2)
    return None


def main() -> None:
    print("=== 1. OpenStax University Physics Volume 2 primary textbook check ===")
    url_94 = "https://openstax.org/books/university-physics-volume-2/pages/9-4-ohms-law"
    url_102 = "https://openstax.org/books/university-physics-volume-2/pages/10-2-resistors-in-series-and-parallel"
    b94 = fetch_text(url_94)
    b102 = fetch_text(url_102)
    print(f"§9.4 sha256_16={hashlib.sha256(b94.encode('utf-8')).hexdigest()[:16]} len={len(b94)}")
    eqs94 = [strip_tags(e) for e in re.findall(r'<div[^>]*data-type="equation"[^>]*>.*?</div>', b94, re.S)]
    has_911 = any("V = I R" in e and "9.11" in e for e in eqs94)
    print("  §9.4 contains Eq. (9.11) V = I R:", has_911)
    assert has_911

    print(f"§10.2 sha256_16={hashlib.sha256(b102.encode('utf-8')).hexdigest()[:16]} len={len(b102)}")
    eqs102 = [strip_tags(e) for e in re.findall(r'<div[^>]*data-type="equation"[^>]*>.*?</div>', b102, re.S)]
    has_102 = any("R S = R 1 + R 2" in e and "10.2" in e for e in eqs102)
    has_series_v = any("V = V 1 + V 2 + V 3" in e and "I = V R 1 + R 2 + R 3 = V R S" in e for e in eqs102)
    print("  §10.2 contains Eq. (10.2) R_S = R_1 + R_2 + ...:", has_102)
    print("  §10.2 contains V = V_1+V_2+V_3 and I = V/(R_1+R_2+R_3) = V/R_S:", has_series_v)
    assert has_102 and has_series_v

    print("\n=== 2. Target counterexample [1, 1, 255] and positive control [1, 1, 254] ===")
    i, r1, r2 = 1, 1, 255
    v_ideal = ideal_drop(i, r1, r2)
    v_wrap = wrapped_u8_sum_then_widen(i, r1, r2)
    v_u16 = widen_u16_before_sum(i, r1, r2)
    print(f"  Counterexample [i={i} A, r1={r1} ohm, r2={r2} ohm]:")
    print(f"    ideal={v_ideal} V | u8_wrap_then_widen={v_wrap} V | widen_u16_before_sum={v_u16} V | loss={v_ideal - v_wrap} V")
    assert v_ideal == 256 and v_wrap == 0 and v_u16 == 256

    v_pos_ideal = ideal_drop(1, 1, 254)
    v_pos_wrap = wrapped_u8_sum_then_widen(1, 1, 254)
    print(f"  Positive control [1, 1, 254]: ideal={v_pos_ideal} V | u8_wrap_then_widen={v_pos_wrap} V | match={v_pos_ideal == v_pos_wrap}")
    assert v_pos_ideal == v_pos_wrap == 255

    print("\n=== 3. Lexicographical search for first mismatch ===")
    first_nonneg = first_lex_mismatch(0, 0, 0)
    first_pos = first_lex_mismatch(1, 1, 1)
    print(f"  First mismatch over [0..255]^3: {list(first_nonneg)}")
    print(f"  First mismatch over [1..255]^3: {list(first_pos)}")
    assert first_nonneg == (1, 1, 255) and first_pos == (1, 1, 255)

    print("\n=== 4. Exhaustive u8 resistance-pair check at i=1 A ===")
    wrap_count = 0
    for a in range(256):
        for b in range(256):
            diff = ideal_drop(1, a, b) - wrapped_u8_sum_then_widen(1, a, b)
            if a + b >= 256:
                assert diff == 256
                wrap_count += 1
            else:
                assert diff == 0
    expected_wrap = 255 * 256 // 2
    print(f"  Pairs with r1+r2 >= 256: {wrap_count} / 65536 (expected {expected_wrap}), all lose exactly 256 V at i=1 A")
    assert wrap_count == expected_wrap

    print("\n=== 5. Scope checks on 'widen both resistances to u16' ===")
    max_u8_sum = 255 + 255
    print(f"  Max sum of two u8 resistances: {max_u8_sum} <= 65535 (u16 max): {max_u8_sum <= 65535}")
    assert max_u8_sum == 510 <= 65535

    # Multiplication overflow if product stays in u16 for u8 i, r1, r2
    max_u8_prod = 255 * 510
    v_mul_ideal = ideal_drop(129, 255, 255)
    v_mul_u16 = widen_u16_sum_and_u16_mul(129, 255, 255)
    print(f"  Max product i*(r1+r2) for u8 inputs: {max_u8_prod} > 65535 (u16 max): {max_u8_prod > 65535}")
    print(f"  u16-product overflow example [129, 255, 255]: ideal={v_mul_ideal} V | u16_mul={v_mul_u16} V | loss={v_mul_ideal - v_mul_u16} V")
    assert max_u8_prod == 130050 > 65535 and v_mul_ideal == 65790 and v_mul_u16 == 254

    # Already-u16 inputs still wrap in u16 addition
    s_u16_wrap = (1 + 65535) & 0xFFFF
    print(f"  Already-u16 inputs [1, 1, 65535]: ideal=65536 V | u16_sum_wrap={s_u16_wrap} V")
    assert s_u16_wrap == 0

    print("\nALL_CHECKS_PASSED")


if __name__ == "__main__":
    main()
