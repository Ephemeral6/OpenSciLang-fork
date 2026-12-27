"""独立复算 Tang et al., Energies 2019, 12(12), 2395 表 3 中 ΔP3 = ΔP − ΔP1 − ΔP2。
输入为从出版版网页表 3 手工转录的百分比（字符串，避免二进制舍入）。"""
from fractions import Fraction as F
import sys

# L/D: (ΔP, ΔU, ΔP1, ΔI, ΔP2, Δρ, ΔP3)，None 表示表中为“-”
TABLE3 = {
    2:  ("-62.2", "-58", "-100.0", "+29", None,   "-71", None),
    4:  ("-43.3", "-43", "-86.8",  "+25", None,   "-50", None),
    6:  ("-31.9", "-31", "-69.2",  "+17", "-1.4", "-55", "+38.7"),
    8:  ("-25.3", "-24", "-54.5",  "+13", None,   "-38", None),
    10: ("-23.1", "-19", "-43.6",  "+11", "-4.9", "-31", "+25.4"),
}

def residual(dp, dp1, dp2):
    if None in (dp, dp1, dp2):
        return None
    return F(dp) - F(dp1) - F(dp2)

def audit(table, formula=residual):
    """返回 (逐行结果, 是否全部相符)。相符判据：小数点后一位完全相等；缺 ΔP2 的行必须无 ΔP3。"""
    ok, rows = True, []
    for ld, (dp, du, dp1, di, dp2, drho, dp3) in sorted(table.items()):
        r = formula(dp, dp1, dp2)
        if r is None:
            good = dp3 is None
        else:
            good = dp3 is not None and r == F(dp3)
        ok &= good
        rows.append((ld, None if r is None else float(r), dp3, good))
    return rows, ok

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    rows, ok = audit(TABLE3)
    print("正式复算：")
    for row in rows:
        print("  L/D=%-2d 复算=%s 表列=%s 相符=%s" % row)
    print("  全部相符:", ok)
    assert ok

    # 交互项不可辨识：同一行任意 (c, i) 只要 c+i=r 都与表中观测量相容
    for ld in (6, 10):
        dp, _, dp1, _, dp2, _, _ = TABLE3[ld]
        r = residual(dp, dp1, dp2)
        for c, i in [(r, 0), (0, r), (F(-1), r + 1)]:
            assert F(dp1) + F(dp2) + c + i == F(dp)
    d = F(TABLE3[10][0]) - F(TABLE3[6][0])
    print("L/D 6→10 串联 ΔP 变化 %+.1f 个百分点" % float(d))
    assert d == F("8.8")

    # 旁证：均匀来流下 ΔP1 与立方律 (1+ΔU)^3-1 的比较（仅作数量级参考）
    print("ΔP1 与立方律参考值：")
    for ld, (dp, du, dp1, *_rest) in sorted(TABLE3.items()):
        cube = ((1 + F(du) / 100) ** 3 - 1) * 100
        print("  L/D=%-2d ΔU=%s%%  立方律 %.1f%%  ΔP1 %s%%  串联 ΔP %s%%" % (ld, du, float(cube), dp1, dp))

    # 分解方式敏感性：若按乘法组合 (1+ΔP)=(1+ΔP1)(1+ΔP2)(1+ΔP3)，余项大不相同
    for ld in (6, 10):
        dp, _, dp1, _, dp2, _, _ = TABLE3[ld]
        m = (1 + F(dp)/100) / ((1 + F(dp1)/100) * (1 + F(dp2)/100)) - 1
        print("  L/D=%d 乘法分解余项 %+.1f%%（加法分解为 %+.1f 个百分点）" % (ld, float(m*100), float(residual(dp, dp1, dp2))))

    # 记录中的合成剖面算例
    assert F("4.4") * (1 - F("0.58")) == F("1.848")
    inner, outer = F("1.248"), F("2.048")
    assert (inner + 3 * outer) / 4 == F("1.848")
    gap = (inner**3 + 3 * outer**3) / 4 - F("1.848") ** 3
    print("合成剖面 U^3 面平均差 =", float(gap), "(m/s)^3；面平均 U^3 =", float((inner**3 + 3*outer**3)/4))
    assert gap == F("0.61728")

    # ---------- 负对照（错误注入），每一项都必须被判为不符 ----------
    print("负对照：")
    neg = 0
    # 1) 符号写错：ΔP − ΔP1 + ΔP2
    _, ok1 = audit(TABLE3, lambda a, b, c: None if None in (a, b, c) else F(a) - F(b) + F(c))
    print("  公式符号错误 -> 判为相符?", ok1); neg += not ok1
    # 2) 转录错误：L/D=6 的 ΔP1 改成 -62.9
    t2 = dict(TABLE3); t2[6] = ("-31.9", "-31", "-62.9", "+17", "-1.4", "-55", "+38.7")
    _, ok2 = audit(t2); print("  ΔP1 转录错误 -> 判为相符?", ok2); neg += not ok2
    # 3) 把缺失的 ΔP2 当成 0 补齐：L/D=4 应无 ΔP3，补 0 后会凭空算出一个值
    _, ok3 = audit(TABLE3, lambda a, b, c: F(a) - F(b) - F(c or "0"))
    print("  缺失 ΔP2 补 0 -> 判为相符?", ok3); neg += not ok3
    # 4) 末位舍入 0.1 的扰动
    t4 = dict(TABLE3); t4[10] = ("-23.1", "-19", "-43.6", "+11", "-4.9", "-31", "+25.5")
    _, ok4 = audit(t4); print("  ΔP3 末位改 0.1 -> 判为相符?", ok4); neg += not ok4
    assert neg == 4
    print("负对照 4/4 被检出")
    return 0

if __name__ == "__main__":
    sys.exit(main())
