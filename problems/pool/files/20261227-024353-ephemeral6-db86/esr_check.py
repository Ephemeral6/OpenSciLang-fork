"""独立复核 arXiv:2211.11461v2 第 9 页表 I/II 及原记录 legacy-fd79671a10be 的运动学表。
只用 mpmath（50 位）。各模型只按表中公式在对数空间给出 ln y(x)，x = 1+z，y = H^2；
s = d ln y / d ln x 用数值微分，根用扫描+二分。运行：python -B esr_check.py
"""
import mpmath as mp

mp.mp.dps = 50
D = mp.mpf
LN10 = mp.log(10)
ok_all = True
fails = []


def chk(name, got, want, tol):
    """want 为印出字符串或 None；tol 为绝对容差。"""
    global ok_all
    if isinstance(want, str):
        good = abs(got - D(want)) <= tol
    else:
        good = bool(want)
    ok_all &= good
    if not good:
        fails.append(name)
    return good


# ---------------- A/B：表 I、II 转录（本次从 PDF 第 9 页文字层与渲染图核对） ----------------
# (表, 秩, 公式, 印出复杂度, 树复杂度, 不同运算符个数 n, 残差, 函数, 参数, 总计)
# 树：按基函数集 {x, a, inv, +, -, *, /, pow} 写出的表达式树，n = 树中不同节点类型数
rows = [
    ("I", 1, "θ0 x^2", 5, 5, 3, "8.36", "5.49", "2.53", "16.39"),          # *(a,*(x,x))
    ("I", 2, "|θ0|^(x^θ1)", 5, 5, 3, "7.97", "5.49", "5.24", "18.70"),     # pow(a,pow(x,a))
    ("I", 3, "θ0|θ1|^(-x)", 5, 5, 4, "7.57", "6.93", "5.58", "20.08"),
    ("I", 4, "θ0 x^θ1", 5, 5, 4, "8.35", "6.93", "5.08", "20.36"),         # *(a,pow(x,a))
    ("I", 5, "x^2(θ0+x)", 7, 7, 4, "8.36", "9.70", "2.53", "20.60"),       # *(*(x,x),+(a,x))
    ("I", 39, "θ0+θ1x^3", 9, 9, 4, "7.28", "12.48", "3.76", "23.51"),     # +(a,*(a,*(x,*(x,x))))
    ("I", 84, "θ0+θ1x^θ2", 7, 7, 5, "7.27", "11.27", "6.52", "25.06"),    # +(a,*(a,pow(x,a)))
    ("II", 1, "θ0 x^x", 5, 5, 4, "706.18", "6.93", "5.11", "718.22"),      # *(a,pow(x,x))
    ("II", 2, "|θ0|^(x^θ1)", 9, 5, 3, "705.11", "5.49", "8.41", "719.01"),
    ("II", 3, "θ0|θ1|^(-x)", 5, 5, 4, "701.79", "6.93", "10.33", "719.05"),
    ("II", 4, "θ0 x^(xθ1)", 7, 7, 4, "702.45", "9.70", "6.98", "719.13"),  # *(a,pow(x,*(x,a)))
    ("II", 5, "|θ0|^(|θ1|^x)", 5, 5, 3, "701.88", "5.49", "12.64", "720.02"),
    ("II", 37, "θ0+θ1x^3", 9, 9, 4, "701.85", "12.48", "8.81", "723.13"),
    ("II", 96, "θ0+θ1x^θ2", 7, 7, 5, "701.64", "11.27", "12.19", "725.10"),
]
print("== B 表内一致性 ==")
for t, r, f, kp, kt, n, res, fun, par, tot in rows:
    s_ok = chk(f"sum {t}{r}", D(res) + D(fun) + D(par), tot, D("0.0100001"))
    f_ok = chk(f"func {t}{r}", kt * mp.log(n), fun, D("0.005"))
    kp_val = kp * mp.log(n)
    flag = "" if kp == kt else f"  <- 印出复杂度 {kp}: {kp}·ln{n} = {mp.nstr(kp_val, 5)} ≠ {fun}"
    print(f"表{t:>2} 秩{r:>3} {f:<16} k={kt} n={n} k·ln n={mp.nstr(kt*mp.log(n),5):>7} 函数={fun:>6} "
          f"和={mp.nstr(D(res)+D(fun)+D(par),7):>7} 总={tot:>7} {'OK' if s_ok and f_ok else 'FAIL'}{flag}")

# 负对照 4：表 II 第 2 行按印出复杂度 9
neg4 = abs(9 * mp.log(3) - D("5.49")) > D("0.005")
print(f"负对照 4：9·ln3 = {mp.nstr(9*mp.log(3),6)}，与 5.49 不符 → 检出={neg4}")
ok_all &= neg4

# ---------------- C：运动学 ----------------
models = {
    ("CC", "lcdm"): lambda x, a=D("3164.02"), b=D("1481.71"): mp.log(a + b * x**3),
    ("P+", "lcdm"): lambda x, a=D("3591.09"), b=D("1773.63"): mp.log(a + b * x**3),
    ("CC", "i-2"): lambda x, a=D("3982.43"), b=D("0.22"): mp.log(a) * x**b,
    ("P+", "i-2"): lambda x, a=D("5280.11"), b=D("0.16"): mp.log(a) * x**b,
    ("CC", "i-3"): lambda x, a=D("1414.43"), b=D("0.31"): mp.log(a) - x * mp.log(b),
    ("P+", "i-3"): lambda x, a=D("1694.95"), b=D("0.32"): mp.log(a) - x * mp.log(b),
    ("CC", "i-5"): lambda x, a=D("3881.85"): 2 * mp.log(x) + mp.log(a + x),
    ("P+", "ii-1"): lambda x, a=D("5345.02"): mp.log(a) + x * mp.log(x),
    ("P+", "ii-5"): lambda x, a=D("1898.47"), b=D("1.14"): mp.log(a) * b**x,
}
zwin = {"CC": D(2), "P+": D("2.26")}


def s_of(lny):
    return lambda x: x * mp.diff(lny, x)


def first_root(f, c, lo, hi, n=4000):
    """f(x)=c 在 [lo,hi] 上的第一个根，按对数网格扫描后二分。"""
    xs = [lo * (hi / lo) ** (D(i) / n) for i in range(n + 1)]
    prev = f(xs[0]) - c
    for a, b in zip(xs, xs[1:]):
        cur = f(b) - c
        if prev == 0:
            return a
        if (prev < 0) != (cur < 0):
            for _ in range(200):
                m = (a + b) / 2
                fm = f(m) - c
                if (fm < 0) == (prev < 0):
                    a, prev = m, fm
                else:
                    b = m
            return (a + b) / 2
        prev = cur
    return None


def lgR(ds, name, x):
    return (models[(ds, name)](x) - models[(ds, "lcdm")](x)) / (2 * LN10)


def maxdev(ds, name, z0, z1, npts=401):
    zs = [z0 + (z1 - z0) * D(i) / (npts - 1) for i in range(npts)]
    return max(abs(mp.e ** (lgR(ds, name, 1 + z) * LN10) - 1) for z in zs)


# 原记录第 4 节表（印出值）
target = {
    ("CC", "lcdm"): ("68.160", "-0.5216", "-0.6811", "0.6224", None, "1.0000", "0.00", "0.000", "0.000", "56.25", False),
    ("P+", "lcdm"): ("73.244", "-0.5041", "-0.6694", "0.5939", None, "1.0000", "0.00", "0.000", "0.000", "59.93", False),
    ("CC", "i-2"): ("63.106", "-0.0881", "-0.3921", "0.5210", "223.32", "0.9433", "7.41", "2.256", "156.82", "1.00", False),
    ("P+", "i-2"): ("72.664", "-0.3143", "-0.5428", "9.5686", "10138.73", "0.6952", "30.48", "-0.479", "36.14", "1.00", False),
    ("CC", "i-3"): ("67.548", "-0.4144", "-0.6096", "0.7077", "4.12", "1.0487", "4.87", "275.43", "2.54e8", "37.61", False),
    ("P+", "i-3"): ("72.779", "-0.4303", "-0.6202", "0.7553", "4.27", "1.0342", "3.83", "267.84", "2.47e8", "41.17", False),
    ("CC", "i-5"): ("62.313", "0.0001", "-0.3332", None, None, "0.8999", "10.01", "-1.258", "-1.585", "0.00", False),
    ("P+", "ii-1"): ("73.110", "-0.5000", "-0.6667", "0.4547", "1.90", "1.9676", "96.76", "1670.18", "4.50e9", "73.11", True),
    ("P+", "ii-5"): ("73.908", "-0.4362", "-0.6241", "0.6326", "2.72", "1.2768", "27.68", "7.36e62", "LGLG", "43.57", False),
}


def tol_of(sv):
    if sv is None:
        return None
    if "e" in sv:
        m, e = sv.split("e")
        dec = len(m.split(".")[1]) if "." in m else 0
        return D("0.6") * D(10) ** (int(e) - dec)
    dec = len(sv.split(".")[1]) if "." in sv else 0
    return D("0.6") * D(10) ** (-dec)


print("\n== C 运动学表（印出 θ 视为精确）==")
hdr = ["H0", "q0", "w0", "z_tr", "z_DEC", "R(zwin)", "maxdev%", "lgR(1100)", "lgR(1e9)", "H(0+)", "phantom"]
results = {}
for key, lny in models.items():
    ds, name = key
    s = s_of(lny)
    s1 = s(D(1))
    H0 = mp.e ** (lny(D(1)) / 2)
    q0, w0 = -1 + s1 / 2, -1 + s1 / 3
    ztr = first_root(s, 2, D(1), D(10) ** 6)
    zdec = first_root(s, 6, D(1), D(10) ** 6)
    ztr = None if ztr is None else ztr - 1
    zdec = None if zdec is None else zdec - 1
    Rw = mp.e ** (lgR(ds, name, 1 + zwin[ds]) * LN10)
    md = 100 * maxdev(ds, name, D(0), zwin[ds])
    l1100 = lgR(ds, name, D(1101))
    if name == "ii-5":
        l1e9 = None  # 见 D 部分的双对数
    else:
        l1e9 = lgR(ds, name, D(10) ** 9 + 1)
    H0p = mp.e ** (lny(D(10) ** -40) / 2)
    xs = [D(10) ** (D(i) / 100) for i in range(-800, 401)]
    phantom = any(s(x) < 0 for x in xs[::5])
    got = (H0, q0, w0, ztr, zdec, Rw, md, l1100, l1e9, H0p, phantom)
    results[key] = got
    line, good = [], True
    for h, g, t in zip(hdr, got, target[key]):
        if h == "phantom":
            gd = (g == t)
            line.append(f"{h}={'YES' if g else 'no'}")
        elif t is None:
            gd = g is None
            line.append(f"{h}=NONE" if g is None else f"{h}={mp.nstr(g, 8)}(应为NONE)")
        elif t == "LGLG":
            gd = True
            line.append(f"{h}=见D")
        else:
            gd = g is not None and chk(f"{key}{h}", g, t, tol_of(t))
            line.append(f"{h}={mp.nstr(g, 9)}")
        if not gd:
            good = False
            fails.append(f"{key} {h}")
    ok_all &= good
    print(f"{ds} {name:<5} {'OK  ' if good else 'FAIL'} " + "  ".join(line))

# 正对照
print("\n== 正对照 ==")
for ds, (a, b) in {"CC": ("3164.02", "1481.71"), "P+": ("3591.09", "1773.63")}.items():
    Om = D(b) / (D(a) + D(b))
    q0 = results[(ds, "lcdm")][1]
    g = abs(q0 - (-1 + D("1.5") * Om)) < D(10) ** -30
    smax = max(s_of(models[(ds, "lcdm")])(D(10) ** (D(i) / 50)) for i in range(0, 301))
    print(f"ΛCDM {ds}: q0 = {mp.nstr(q0, 12)}，-1+1.5Ωm = {mp.nstr(-1+D('1.5')*Om, 12)}；x∈[1,1e6] 上 max s = {mp.nstr(smax, 10)} < 3 → {g and smax < 3}")
    ok_all &= g and smax < 3
xi = [D("1.3"), D(7), D(250)]
dmax = max(abs(s_of(models[("CC", "i-2")])(x) - D("0.22") * mp.log(D("3982.43")) * x ** D("0.22")) for x in xi)
print(f"程序自检：i-2 数值微分 s 与 θ1·ln y 相差 {mp.nstr(dmax, 3)}")
ok_all &= dmax < D(10) ** -30

# ---------------- D：补充数值 ----------------
print("\n== D 补充数值 ==")


def extrema(ds, name, z1):
    f = lambda z: mp.diff(lambda t: lgR(ds, name, 1 + t), z)
    out, n = [], 2000
    zs = [z1 * D(i) / n for i in range(n + 1)]
    for a, b in zip(zs, zs[1:]):
        fa, fb = f(a), f(b)
        if (fa < 0) != (fb < 0):
            r = mp.findroot(f, (a, b), solver="anderson")
            out.append((r, mp.e ** (lgR(ds, name, 1 + r) * LN10)))
    return out


for ds, want in [("P+", [("0.180842", "0.999790"), ("1.223266", "0.961681")]),
                 ("CC", [("0.302160", "1.004988"), ("1.056691", "0.989801")])]:
    ex = extrema(ds, "i-3", zwin[ds])
    good = len(ex) == 2 and all(chk("ext", z, wz, D("6e-7")) and chk("extR", R, wR, D("6e-7"))
                                for (z, R), (wz, wR) in zip(ex, want))
    ok_all &= good
    print(f"i-3 {ds}: 内部极值 " + "; ".join(f"z={mp.nstr(z, 8)} R={mp.nstr(R, 8)}" for z, R in ex) + f"  {'OK' if good else 'FAIL'}")
md_p = 100 * max([abs(R - 1) for _, R in extrema("P+", "i-3", zwin["P+"])] +
                 [abs(mp.e ** (lgR("P+", "i-3", 1 + z) * LN10) - 1) for z in (D(0), zwin["P+"])])
md_c = 100 * abs(mp.e ** (lgR("CC", "i-3", D(3)) * LN10) - 1)
g = chk("i3P", md_p, "3.8318746", D("6e-8")) and chk("i3C", md_c, "4.8711931", D("6e-8"))
ok_all &= g
print(f"i-3 精确 max|R-1|：P+ {mp.nstr(md_p, 10)}%（印 3.8318746%），CC z=2 处 {mp.nstr(md_c, 10)}%（印 4.8711931%） {'OK' if g else 'FAIL'}")

s_ii1 = s_of(models[("P+", "ii-1")])
xm = mp.findroot(lambda x: mp.diff(s_ii1, x), D("0.13"))
wmin = -1 + s_ii1(xm) / 3
g = chk("wmin", wmin, "-1.045112", D("6e-7")) and abs(xm - mp.e ** -2) < D(10) ** -20
ok_all &= g
print(f"ii-1：w_eff 最小值 {mp.nstr(wmin, 10)} 在 x = {mp.nstr(xm, 12)}（e^-2 = {mp.nstr(mp.e**-2, 12)}）；s<0 区间上端 {mp.nstr(first_root(s_ii1, 0, D('1e-6'), D(1)), 12)}（1/e = {mp.nstr(1/mp.e, 12)}） {'OK' if g else 'FAIL'}")

Lmax = mp.log(D("1.7976931348623157e308"))
lny5 = models[("P+", "ii-5")]
s5 = s_of(lny5)
ov = {
    "y 溢出 z": (first_root(lambda x: lny5(x), Lmax, D(1), D(100)) - 1, "33.68"),
    "H 溢出 z": (first_root(lambda x: lny5(x) / 2, Lmax, D(1), D(100)) - 1, "38.97"),
    "s 溢出 x": (first_root(lambda x: mp.log(s5(x)), Lmax, D(1000), D(6000)), "5351.58"),
    "ln y 溢出 x": (first_root(lambda x: mp.log(lny5(x)), Lmax, D(1000), D(6000)), "5401.59"),
    "1.14^x 溢出 x": (first_root(lambda x: x * mp.log(D("1.14")), Lmax, D(1000), D(6000)), "5417.02"),
}
for k, (v, w) in ov.items():
    g = chk(k, v, w, tol_of(w))
    ok_all &= g
    print(f"ii-5 {k} = {mp.nstr(v, 9)}（印 {w}） {'OK' if g else 'FAIL'}")

x9 = D(10) ** 9 + 1
for lab, b in [("十进制 1.14", D("1.14")), ("float64 1.14", mp.mpf(1.14))]:
    lny_ = mp.log(D("1898.47")) * b ** x9
    lgy = lny_ / LN10
    lglgy = mp.log10(lgy)
    lglgR = mp.log10((lny_ - models[("P+", "lcdm")](x9)) / (2 * LN10))
    print(f"ii-5 z=1e9（{lab}）：lg(lg R) = {mp.nstr(lglgR, 17)}，lg(lg y) = {mp.nstr(lglgy, 17)}，差 = {mp.nstr(lglgy-lglgR, 8)}")
    if lab.startswith("float"):
        g = chk("lglgR", lglgR, "56904851.61", D("0.006")) and chk("lglgy", lglgy, "56904851.91", D("0.006"))
        g &= abs(lglgR - D("56904851.60800985")) < D("1e-8") and abs(lglgy - D("56904851.90903985")) < D("1e-8")
        ok_all &= g
        print(f"    与印出 56904851.61 / 56904851.91 及 float64 值 …60800985 / …90903985 比较 {'OK' if g else 'FAIL'}")

print("\nCC 实测红移范围 [0.07, 1.965]，401 点：")
for name, w in [("i-2", "5.421"), ("i-3", "4.431"), ("i-5", "9.595")]:
    v = 100 * maxdev("CC", name, D("0.07"), D("1.965"))
    g = chk("raw" + name, v, w, tol_of(w))
    ok_all &= g
    print(f"  {name}: {mp.nstr(v, 7)}%（印 {w}%） {'OK' if g else 'FAIL'}")

print("\n舍入敏感性：")
for b, w in [("0.155", "12.996"), ("0.165", "7.166")]:
    f = lambda x, b=D(b): mp.log(D("5280.11")) * x ** b
    v = first_root(s_of(f), 2, D(1), D(10) ** 6) - 1
    g = chk("rt" + b, v, w, tol_of(w)); ok_all &= g
    print(f"  P+ i-2 θ1={b}: z_tr = {mp.nstr(v, 8)}（印 {w}） {'OK' if g else 'FAIL'}")
v = mp.e ** (0.5 * ((mp.log(D("1414.43")) - 3 * mp.log(D("0.3051"))) - models[("CC", "lcdm")](D(3))))
g = chk("i3r", v, "1.0741", tol_of("1.0741")); ok_all &= g
print(f"  CC i-3 θ1=0.3051: R(2) = {mp.nstr(v, 8)}（印 1.0741） {'OK' if g else 'FAIL'}")
for b, w in [("1.135", "5.82e60"), ("1.145", "9.11e64")]:
    v = (mp.log(D("1898.47")) * D(b) ** 1101 - models[("P+", "lcdm")](D(1101))) / (2 * LN10)
    g = chk("r5" + b, v, w, tol_of(w)); ok_all &= g
    print(f"  P+ ii-5 θ1={b}: log10 R(1100) = {mp.nstr(v, 6)}（印 {w}） {'OK' if g else 'FAIL'}")

# ---------------- 负对照 ----------------
print("\n== 负对照（错误注入）==")
s1 = s_of(models[("CC", "lcdm")])(D(1))
n1 = abs((-1 + s1) - D("-0.5216")) > D("0.001")
print(f"1 q = -1+s：ΛCDM(CC) q0 = {mp.nstr(-1+s1, 6)} ≠ -0.5216 → 检出={n1}")
bad3 = lambda x: mp.log(D("1414.43")) + x * mp.log(D("0.31"))
r = first_root(s_of(bad3), 2, D(1), D(10) ** 6)
n2 = r is None or abs(r - 1 - D("0.7077")) > D("0.001")
print(f"2 i-3 指数符号反写：z_tr = {'NONE' if r is None else mp.nstr(r-1, 6)}，s(1) = {mp.nstr(s_of(bad3)(D(1)), 6)} → 检出={n2}")
v400 = 100 * maxdev("P+", "i-2", D(0), D("2.26"), npts=400)
vw = 100 * maxdev("P+", "i-2", D(0), D("1.965"))
n3 = abs(vw - D("30.48")) > D("0.006")
print(f"3 P+ i-2：400 点 {mp.nstr(v400, 6)}%（端点在网格上，与 401 点同为最大偏差处，未检出）；窗口 [0,1.965] {mp.nstr(vw, 6)}% → 检出={n3}")
Rbad = mp.e ** (0.5 * (models[("P+", "i-2")](D("3.26")) - models[("CC", "lcdm")](D("3.26"))))
n5 = abs(Rbad - D("0.6952")) > D("0.001")
print(f"5 P+ i-2 用 ΛCDM(CC) 作参照：R(2.26) = {mp.nstr(Rbad, 6)} ≠ 0.6952 → 检出={n5}")
ok_all &= n1 and n2 and n3 and n5

print("\n总判定：", "全部通过" if ok_all else f"存在失败：{fails}")
