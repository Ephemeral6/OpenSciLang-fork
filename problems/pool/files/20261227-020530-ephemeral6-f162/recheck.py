"""独立复核 Kuo 2025 表 3 的爱丁顿比：用来源表 5 自己印出的 log L_Edd，而不假设系数。
仅用 Python 标准库。可选参数：出版社 HTML 与 arXiv PDF 的 pdftotext -layout 文本路径，用来核对下列手抄数据。
"""
import sys, re, html, statistics
sys.stdout.reconfigure(encoding="utf-8")
from math import log10

# 来源：Kuo et al. 2020, MNRAS / arXiv:1910.14314v2, p.15, Table 5
# 列：名称, 盘型, logM, logL2-10, logL[OIII], 是否无红化改正(c), logLbol_x, logLbol_OIII, logLEdd, lambda
T5 = """NGC1068 III 6.90 43.34 42.8 0 44.79 45.58 45.00 0.62
NGC1194 III 7.81 42.78 39.9 1 44.23 43.44 45.90 0.02
NGC2273 III 6.88 42.30 40.5 0 43.75 43.28 44.96 0.06
NGC2960 III 7.06 42.30 40.5 0 43.75 43.28 45.15 0.04
NGC3393 III 7.49 42.73 41.3 0 44.18 44.08 45.58 0.04
NGC4258 III 7.60 40.63 39.1 0 41.63 41.88 45.69 0.00009
NGC5495 III 7.02 - 39.8 0 - 42.58 45.11 0.003
NGC5765b III 7.66 - 41.6 0 - 44.38 45.76 0.04
NGC6323 III 6.97 - 40.4 1 - 43.94 45.06 0.08
NGC6264 III 7.46 42.60 41.3 1 44.05 44.84 45.55 0.03
UGC3789 III 7.01 42.30 41.3 0 43.75 44.08 45.10 0.04
J0437+2456 III 6.46 - 39.0 1 - 42.54 44.55 0.01
IC2560 III 6.54 42.98 41.0 0 44.43 43.78 44.64 0.62
UGC6093 III 7.42 - 40.6 0 - 43.38 45.51 0.007
NGC1320 II 6.74 42.70 41.0 0 44.15 43.78 44.83 0.21
NGC3079 II 6.30 42.15 40.4 0 43.60 43.18 44.39 0.16
NGC4388 II 6.92 43.18 41.9 0 44.63 44.70 45.01 0.42
NGC4945 II 6.15 41.43 - 0 42.88 - 44.23 0.04
NGC5728 II <6.91 42.94 42.0 0 44.39 44.78 <45.01 >0.24
Mrk1 II 6.51 42.50 41.4 1 43.95 44.97 44.60 0.22
Mrk1210 II 7.15 43.20 42.4 0 44.65 45.18 45.24 0.25
Circinus II 6.23 42.32 40.9 0 43.76 43.68 44.32 0.28"""

# 来源：Kuo 2025, Universe 11(12) 415, HTML 版 Table 3
# 列：名称, 盘型, 距离, logM, logLbol_x, logLbol_OIII, lambda
T3 = """NGC1068 III 10.1 6.90 44.79 45.58 0.62
NGC1194 III 53.2 7.81 44.23 43.44 0.16
NGC2273 III 25.7 6.88 43.75 43.28 0.06
NGC2960 III 72.2 7.06 43.75 43.28 0.04
NGC3393 III 56.2 7.49 44.18 44.08 0.04
NGC4258 III 7.6 7.60 41.63 41.88 0.00009
NGC5495 III 95.7 7.02 - 42.58 0.01
NGC5765b III 117.0 7.66 - 44.38 0.17
NGC6323 III 106.0 6.97 - 43.94 0.06
NGC6264 III 139.4 7.46 44.05 44.84 0.03
UGC3789 III 45.4 7.01 43.75 44.08 0.04
J0437+2456 III 65.3 6.46 - 42.54 0.008
UGC6093 III 153.2 7.42 - 43.38 0.03
NGC1320 II 38.6 6.74 44.15 43.78 0.21
NGC3079 II 18.7 6.30 43.60 43.18 0.48
NGC4388 II 42.1 6.92 44.63 44.70 0.41
NGC4945 II 11.9 6.15 42.88 - 0.04
NGC5728 II 44.0 6.83 44.39 44.78 0.30
Mrk1 II 66.3 6.45 43.95 44.97 0.26
Mrk1210 II 63.3 7.15 44.65 45.18 0.25
Circinus II 4.2 6.23 43.76 43.68 0.28"""

t5 = {r.split()[0]: r.split() for r in T5.splitlines()}
t3 = [r.split() for r in T3.splitlines()]

def half(s):
    s = s.lstrip('<>')
    return 0.5 * 10 ** (-len(s.split('.')[1])) if '.' in s else 0.5

def interval(lbol, ledd, dl=0.005, de=0.005):
    return 10 ** (lbol - dl - ledd - de), 10 ** (lbol + dl - ledd + de)

def compatible(lam_str, lo, hi):
    y, h = float(lam_str), half(lam_str)
    return not (lo > y + h or hi < y - h)

def pick(lx, lo3):
    return float(lx) if lx != '-' else float(lo3)

def check_t3(rows, label):
    bad = []
    for name, typ, dist, m, lx, lo3, lam in rows:
        E = t5[name][8]
        if E.startswith('<'):
            # NGC 5728：来源只有上限；表 3 改用 6.83，用 logM + 38.100 代替（仅供参考，计入单列）
            E = f"{float(m) + 38.100:.2f}"
        lo, hi = interval(pick(lx, lo3), float(E))
        ok = compatible(lam, lo, hi)
        c = 10 ** (pick(lx, lo3) - float(E))
        if not ok:
            bad.append(name)
        if label == 'T3':
            print(f"  {name:11s} λ表3={lam:8s} 区间=[{lo:.5g},{hi:.5g}] 中心={c:.5g} 表5={t5[name][9]:8s} {'相容' if ok else '不相容'}")
    return bad

def check_t5(rows):
    bad, n = [], 0
    for r in rows:
        name, typ, m, l210, lo3, cflag, lx, lbo, E, lam = r
        if E.startswith('<'):
            continue
        n += 1
        lo, hi = interval(pick(lx, lbo), float(E))
        if not compatible(lam, lo, hi):
            bad.append(name)
    return n, bad

print("== 1. 表 3 逐行（L_Edd 取来源表 5 第 8 列）")
bad3 = check_t3(t3, 'T3')
print("  不相容：", len(bad3), bad3)
n5, bad5 = check_t5(t5.values())
print("== 1b. 来源表 5 自检：检验", n5, "行，不相容", bad5)

print("== 2. 来源表 5 内部链条")
k = []
for r in t5.values():
    name, typ, m, l210, lo3, cflag, lx, lbo, E, lam = r
    if l210 != '-':
        kb = 10 if name == 'NGC4258' else 28
        p = float(l210) + log10(kb)
        if abs(p - float(lx)) > 0.0051 + 0.005:
            print("  X 射线链不符", name, p, lx)
    if lo3 != '-':
        kb = 3500 if cflag == '1' else 600
        p = float(lo3) + log10(kb)
        if abs(p - float(lbo)) > 0.05 + 0.0051:
            print("  [OIII] 链不符", name, round(p, 3), lbo)
    if not E.startswith('<'):
        k.append((name, round(float(E) - float(m), 3)))
ks = [x[1] for x in k]
print("  X 射线与 [OIII] 链检查完毕（未打印即全部相容）")
print("  logL_Edd − logM 范围：", min(ks), max(ks), "；log(1.26e38) =", round(38 + log10(1.26), 4))

print("== 1c. 变体：L_Edd 由表 3 自己的 logM 加来源表 5 实际用的系数范围（见第 2 步）")
cmin, cmax = min(ks), max(ks)
def check_own(rows, verbose=False):
    bad = []
    for name, typ, dist, m, lx, lo3, lam in rows:
        l = pick(lx, lo3)
        lo, hi = 10 ** (l - 0.005 - float(m) - 0.005 - cmax), 10 ** (l + 0.005 - float(m) + 0.005 - cmin)
        if not compatible(lam, lo, hi):
            bad.append(name)
        if verbose and name in ('Mrk1', 'NGC5728'):
            print(f"  {name}: 表3 logM={m}, 区间=[{lo:.4f},{hi:.4f}], 表3 λ={lam}")
    return bad
bad_c = check_own(t3, True)
print("  不相容：", len(bad_c), bad_c)

print("== 3. 转录比对（表 3 对 表 5）")
for name, typ, dist, m, lx, lo3, lam in t3:
    s = t5[name]
    for lab, a, b in (("logM", m, s[2]), ("logLbol,x", lx, s[6]), ("logLbol,[OIII]", lo3, s[7]), ("λ", lam, s[9]), ("盘型", typ, s[1])):
        if a != b:
            print(f"  {name:11s} {lab:14s} 表3={a:8s} 表5={b}")
print("  表 5 有而表 3 无：", sorted(set(t5) - {r[0] for r in t3}))

print("== 4. 三峰盘中位数")
tri3 = [float(r[6]) for r in t3 if r[1] == 'III']
tri5 = [float(r[9]) for r in t5.values() if r[1] == 'III']
tri5b = [float(r[9]) for n_, r in t5.items() if r[1] == 'III' and n_ != 'IC2560']
print("  表 3（13 个）中位数", statistics.median(tri3), " 表 5（14 个，含 IC 2560）", statistics.median(tri5), " 表 5 去 IC 2560", statistics.median(tri5b))
print("  表 3 三峰盘 λ≥0.1：", [r[0] for r in t3 if r[1] == 'III' and float(r[6]) >= 0.1])
print("  表 3 三峰盘 λ≤0.015 的个数：", sum(x <= 0.015 for x in tri3), "/", len(tri3))
print("  表 5 三峰盘 λ≥0.1：", [n_ for n_, r in t5.items() if r[1] == 'III' and float(r[9]) >= 0.1])

print("== 5. 正负对照")
pos = check_t3([r for r in t3 if r[0] == 'NGC1068'], 'ctl')
print("  正对照 NGC 1068 检出不相容：", pos, "（应为空）")
def inj(f):
    return [f(list(r)) for r in t3 if r[0] in ('NGC1068', 'NGC2273', 'NGC4388', 'Circinus')]
def times3(r): r[6] = f"{float(r[6])*3:.2f}"; return r
def mass7(r): r[3] = f"{float(r[3])+7:.2f}"; return r  # 若把 log M 读成以 10^7 M⊙ 为单位
def swap(r):
    if r[4] != '-' and r[5] != '-':
        r[4], r[5] = r[5], r[4]
    return r
for lab, f in (("λ×3", times3), ("质量多乘 10^7", mass7), ("X 与 [OIII] 互换", swap)):
    print(f"  负对照 {lab}：4 行中检出 第1步 {len(check_t3(inj(f), 'ctl'))} / 第1c步 {len(check_own(inj(f)))}")
print("  正对照（第1c步）NGC 1068、2273、4388、Circinus 检出：", check_own(inj(lambda r: r)))
# 负对照的另一面：只改质量 −0.01 不应被检出（舍入以内），改 +0.3 应被检出
nbad = sum(1 for r in t5.values() if r[4] != '-' and abs(float(r[4]) + log10(3500) - float(r[7])) > 0.0551)
print("  负对照 第2步 [OIII] 一律用 3500：不符行数", nbad, "（有改正的行应全部不符）")
nbad = sum(1 for r in t5.values() if r[3] != '-' and abs(float(r[3]) + log10(28) - float(r[6])) > 0.0101)
print("  负对照 第2步 X 射线一律用 28：不符行数", nbad, "（应只有 NGC 4258）")

if len(sys.argv) > 2:
    print("== 6. 手抄数据核对")
    h = open(sys.argv[1], encoding='utf-8').read()
    txt = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', h)))
    miss = 0
    for name, typ, dist, m, lx, lo3, lam in t3:
        nm = re.sub(r'^(NGC|UGC|Mrk)', r'\1 ', name)
        pat = ' '.join([nm, typ, dist, m, lx, lo3, lam])
        if pat not in txt:
            miss += 1; print("  HTML 中未找到：", pat)
    print("  表 3 共", len(t3), "行，未找到", miss)
    p = open(sys.argv[2], encoding='utf-8', errors='replace').read()
    p = re.sub(r'\s+', ' ', p)
    miss = 0
    for name, r in t5.items():
        nm = re.sub(r'^(NGC|UGC|Mrk|IC)', r'\1 ', name)
        tail = ' '.join(x if x != '-' else '--' for x in r[6:10])
        if tail not in p:
            miss += 1; print("  PDF 文本中未找到：", name, tail)
    print("  表 5 共", len(t5), "行（后四列），未找到", miss)
