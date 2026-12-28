# Own transcription of Zhang Yuwei 2022, Table 5 (p.193), 15 rows; 13a/13b split.
# (row, X, M, D, Y); None = not comparable (ellipsis, box or bracket in segment).
ROWS = [
    ("6994", "羴", "其", "眔", "沚"),
    ("39941", None, None, None, None),  # 羴……戎眔沚
    ("7000", None, None, None, None),   # 沚〔不〕戎眔〔羴〕
    ("7001", "沚", "不", "眔", "羴"),
    ("E192", None, None, None, None),   # ……羴……眔沚
    ("E618", None, None, None, None),   # 羴……戎眔沚
    ("6848", "A", "其", "眔", "B"),
    ("6849", "A", "其", "", "B"),       # printed in table
    ("7004", None, None, None, None),   # 羴其戎〔眔〕C
    ("13a", "沚", "其", "", "羴"),
    ("13b", "沚", "弗", "", "羴"),
    ("6997", None, None, None, None),   # 癸……戎羴
    ("6998", "沚", "其+G", "", "羴"),
    ("6851", None, None, None, None),   # A□戎B
    ("7005", None, None, None, None),   # 羴□戎C
]

def run(rows, label):
    c = [r for r in rows if r[1] is not None]
    only_d, only_neg, both = [], [], []
    for i in range(len(c)):
        for j in range(i + 1, len(c)):
            a, b = c[i], c[j]
            if (a[1], a[4]) != (b[1], b[4]):
                continue
            dm, dd = a[2] != b[2], a[3] != b[3]
            if dd and not dm:
                only_d.append((a[0], b[0]))
            if dm and not dd and {a[2], b[2]} == {"不", "弗"}:
                only_neg.append((a[0], b[0]))
            if dm and dd and {a[2], b[2]} == {"不", "弗"}:
                both.append((a[0], b[0]))
    print(f"{label}: comparable {len(c)}/{len(rows)}; only-眔 {only_d}; only-不/弗 {only_neg}; 不/弗+眔 {both}")

run(ROWS, "printed")
run([r if r[0] != "6849" else ("6849", "A", "其", "眔", "B") for r in ROWS], "6849 as ex.(9)")
run([r for r in ROWS if r[0] != "6849"], "6849 set aside")
