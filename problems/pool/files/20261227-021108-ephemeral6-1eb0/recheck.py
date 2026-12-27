"""独立复核 Nyeki 等 (2019) 表 6 的八个占比。只用 Python 标准库。"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
ST = ["LOC", "PAY", "DAV", "JFJ"]
# 表 3 DLR（W m-2 decade-1）：全天 LLS、全天 Sen、晴空 LLS、晴空 Sen。正式版第 13235 页；讨论稿与修改稿 Table 3 相同（见 versions.txt）
DLR = {"LOC": (2.5, 2.5, 2.9, 3.2), "PAY": (0.9, 0.9, 2.4, 2.5),
       "DAV": (2.7, 3.2, 4.8, 5.8), "JFJ": (4.3, 5.9, 5.4, 5.9)}
# 表 6：晴空长波差异趋势 LLS、Sen，括号占比 LLS、Sen。正式版第 13237 页
T6 = {"LOC": (0.3, 0.3, 10, 9), "PAY": (1.2, 1.3, 51, 46),
      "DAV": (3.4, 3.1, 70, 60), "JFJ": (3.8, 4.6, 70, 78)}

def ok(n, t, k, dn=0.05, dt=0.05, dk=0.5):
    lo, hi = 100 * (n - dn) / (t + dt), 100 * (n + dn) / (t - dt)
    return lo <= k + dk and hi >= k - dk, lo, hi

print("== 1. 同站同方法配对")
bad = []
for s in ST:
    for j, m in enumerate(("LLS", "Sen")):
        n, k, t = T6[s][j], T6[s][2 + j], DLR[s][2 + j]
        c, lo, hi = ok(n, t, k)
        print(f"  {s} {m}: {n}/{t} = {100*n/t:.2f}%  范围 {lo:.2f}–{hi:.2f}  印 {k}%  {'相容' if c else '不相容'}")
        if not c: bad.append(f"{s}-{m}")
print("  不相容：", bad)

print("== 3a. 12 种配对规则各能解释几格")
labels = {0: "全天LLS", 1: "全天Sen", 2: "晴空LLS", 3: "晴空Sen"}
rules = []
for num in ("同", "LLS", "Sen"):
    for den in ("晴空同", "晴空LLS", "晴空Sen", "全天同"):
        cnt, which = 0, []
        for s in ST:
            for j in (0, 1):
                nj = j if num == "同" else (0 if num == "LLS" else 1)
                dj = {"晴空同": 2 + j, "晴空LLS": 2, "晴空Sen": 3, "全天同": j}[den]
                c = ok(T6[s][nj], DLR[s][dj], T6[s][2 + j])[0]
                cnt += c
                if not c: which.append(f"{s}-{'LLS' if j == 0 else 'Sen'}")
        rules.append((cnt, num, den, which))
for cnt, num, den, which in sorted(rules, reverse=True):
    print(f"  分子={num:3s} 分母={den:5s} 相容 {cnt}/8  不相容 {which}")
print("  能解释全部 8 格的规则：", [r[1:3] for r in rules if r[0] == 8])

print("== 3b. PAY-Sen、DAV-Sen：哪些表 3 DLR 印值作分母可行（分子取表 6 同格或同站 LLS）")
for s, j in (("PAY", 1), ("DAV", 1)):
    k = T6[s][3]
    for nj, nl in ((1, "Sen"), (0, "LLS")):
        n = T6[s][nj]
        hits = [f"{s2}{labels[d]}={DLR[s2][d]}" for s2 in ST for d in range(4) if ok(n, DLR[s2][d], k)[0]]
        need = ((n - 0.05) / ((k + 0.5) / 100), (n + 0.05) / ((k - 0.5) / 100))
        print(f"  {s} 印 {k}%，分子 {nl}={n}：所需分母 {need[0]:.3f}–{need[1]:.3f}，可行 {hits}")

print("== 4. 对照")
print("  正对照 DAV-LLS 3.4/4.8 对 70%：", ok(3.4, 4.8, 70)[0], "（应 True）")
print("  负对照 DAV-LLS 改为 75%：", ok(3.4, 4.8, 75)[0], "（应 False）")
print("  负对照 JFJ-Sen 改为 73%：", ok(4.6, 5.9, 73)[0], "（应 False）")
print("  负对照 PAY-LLS 分子分母对调 2.4/1.2 对 51%：", ok(2.4, 1.2, 51)[0], "（应 False）")
print("  负对照 LOC-LLS 改为 15%：", ok(0.3, 2.9, 15)[0], "（应 False）")
