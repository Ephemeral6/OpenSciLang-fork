"""独立复算 Qin et al., Materials 2025, 18(6), 1240：表 6 抗压强度代入式 (12)、式 (13)。
表值从 Europe PMC 开放获取 XML（PMC11944091）转录。E 公式原文单位为 MPa，这里换算成 GPa。"""
from fractions import Fraction as F
import math, sys

# 等级: [(掺量%, f_cu MPa, f_ck MPa, 表6 E GPa)]
T6 = {
 "C20": [(100,"26.4","15.85","27.2"),(80,"28.5","17.04","26.9"),(60,"25.0","17.66","26.7"),(40,"27.4","19.53","26.5"),(20,"28.1","19.15","27.6"),(0,"24.9","17.33","26.1")],
 "C30": [(100,"28.3","17.08","30.5"),(80,"28.8","16.59","30.8"),(60,"28.6","18.74","30.9"),(40,"32.6","19.69","31.3"),(20,"32.0","20.02","31.5"),(0,"31.9","22.58","31.8")],
 "C40": [(100,"35.7","15.37","32.6"),(80,"35.8","16.59","33.1"),(60,"35.6","17.06","33.5"),(40,"38.3","20.67","33.8"),(20,"41.1","28.18","34.2"),(0,"42.9","30.75","34.9")],
 "C50": [(100,"36.6","16.38","33.4"),(80,"42.6","18.31","34.2"),(60,"40.7","18.84","34.9"),(40,"46.6","24.07","35.2"),(20,"53.5","37.57","36.0"),(0,"56.2","39.75","37.1")],
}
# 表 9 的 Test Value 与 Equation (12) 列，同顺序
T9 = {
 "C20": [("27.2","28.45"),("26.9","29.26"),("26.7","27.87"),("26.5","28.85"),("27.6","29.11"),("26.1","27.83")],
 "C30": [("30.5","29.19"),("30.8","29.37"),("30.9","29.30"),("31.3","30.63"),("31.5","30.45"),("31.8","30.42")],
 "C40": [("32.6","31.53"),("33.1","31.55"),("33.5","31.50"),("33.8","32.20"),("34.2","32.85"),("34.9","33.24")],
 "C50": [("33.4","31.77"),("34.2","33.17"),("34.9","32.76"),("35.2","33.96"),("36","35.10"),("37.1","35.49")],
}

def E_gpa(f, a, b):
    """E = 1e5/(a + b/f) MPa -> GPa；要求 f>0。"""
    f = F(f)
    if f <= 0:
        raise ValueError("f_cu 必须为正")
    return F(100) / (F(a) + F(b) / f)

def eq12(f): return E_gpa(f, "2.2", "34.7")
def eq13(f): return E_gpa(f, "1.83", "46.15")

def control_eq12(fcol=1, fn=eq12, tol=F("0.005")):
    """正对照：用表6的 f 重算表9式(12)列，判据为与两位小数表值相差 ≤ 0.005 GPa（四舍五入半格）。"""
    bad = []
    for g in T6:
        for (pct, *vals), (test, e12) in zip(T6[g], T9[g]):
            assert F(vals[2]) == F(test), (g, pct)  # 表6 E 与表9 Test Value 一致
            v = fn(vals[fcol - 1])
            if abs(v - F(e12)) > tol:
                bad.append((g, pct, float(v), e12))
    return bad

def main():
    sys.stdout.reconfigure(encoding="utf-8")
    bad = control_eq12()
    print("正对照：式(12) 重算表9列，24 行中不符 %d 行" % len(bad), bad)
    assert not bad

    # 目标配对
    fa, ea = F("28.5"), F("26.9")   # C20, 80%
    fb, eb = F("28.6"), F("30.9")   # C30, 60%
    pa, pb = eq13(fa), eq13(fb)
    print("C20-80%%: f=28.5 MPa, 式(13)=%.7f GPa, 测试 26.9" % float(pa))
    print("C30-60%%: f=28.6 MPa, 式(13)=%.7f GPa, 测试 30.9" % float(pb))
    print("预测差 %.5f GPa，测试差 %.1f GPa" % (float(pb - pa), float(eb - ea)))
    assert F("0.04766") < pb - pa < F("0.04767") and eb - ea == 4

    # 显示精度半格（±0.05）下的界
    lo = eq13("28.65") - eq13("28.45")
    dmax = max(F(4615) / (F("1.83") * F(x) + F("46.15")) ** 2 for x in ("28.45",))
    print("f 各取 ±0.05 时预测差上界 %.4f GPa；g'(28.45)=%.4f GPa/MPa；测试差下界 %.1f GPa" % (float(lo), float(dmax), float((eb - F("0.05")) - (ea + F("0.05")))))

    # 全表：式(13) 残差，以及抗压强度相差 ≤0.5 MPa 的跨等级配对中测试模量差
    res = []
    rows = [(g, pct, F(fc), F(e)) for g in T6 for pct, fc, fk, e in T6[g]]
    for g, pct, fc, e in rows:
        res.append(float(e - eq13(fc)))
    rmse = math.sqrt(sum(r * r for r in res) / len(res))
    print("式(13) 对 24 行的残差：最小 %.2f，最大 %.2f，RMSE %.2f GPa" % (min(res), max(res), rmse))
    pairs = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, b = rows[i], rows[j]
            if abs(a[2] - b[2]) <= F("0.5"):
                pairs.append((a[0], a[1], float(a[2]), b[0], b[1], float(b[2]), float(abs(a[3] - b[3])), float(abs(eq13(a[2]) - eq13(b[2])))))
    pairs.sort(key=lambda p: -p[6])
    print("f_cu 相差 ≤0.5 MPa 的配对共 %d 对；测试模量差最大的前 5 对：" % len(pairs))
    for p in pairs[:5]:
        print("  %s-%d%% (%.1f) vs %s-%d%% (%.1f): 测试差 %.1f GPa, 式(13)差 %.3f GPa" % p)

    nonzero = [float(F(fc)) for g in T6 for pct, fc, fk, e in T6[g] if pct > 0]
    allf = [float(F(fc)) for g in T6 for pct, fc, fk, e in T6[g]]
    print("f_cu 全表范围 [%.1f, %.1f]，非零掺量 [%.1f, %.1f]" % (min(allf), max(allf), min(nonzero), max(nonzero)))

    # ---------- 负对照 ----------
    neg = 0
    b1 = control_eq12(fcol=2)                                   # 误用轴心抗压强度 f_ck
    print("负对照1 误用 f_ck：不符 %d/24" % len(b1)); neg += len(b1) > 0
    b2 = control_eq12(fn=lambda f: E_gpa(f, "2.2", "37.4"))     # 系数转录错误 34.7->37.4
    print("负对照2 系数 34.7 误为 37.4：不符 %d/24" % len(b2)); neg += len(b2) > 0
    b3 = control_eq12(fn=lambda f: eq12(f) / 1000)                # 单位换算多除 1000
    print("负对照3 单位换算错 1000 倍：不符 %d/24" % len(b3)); neg += len(b3) > 0
    try:
        eq13(0); print("负对照4 f=0 被接受"); 
    except ValueError:
        print("负对照4 f=0 被拒绝"); neg += 1
    # 5) 若把配对的测试值换成同一值，测试差应为 0 而非 4，检测语句应失败
    ok5 = (F("26.9") - F("26.9")) == 4
    print("负对照5 测试值相同时“差 4 GPa”判为成立?", ok5); neg += not ok5
    assert neg == 5
    print("负对照 5/5 被检出")

if __name__ == "__main__":
    sys.exit(main())
