"""从 MDPI 网页解析 Universe 12 (2026) 209 的表 A2（本复核自写）。

用法：python -I -X utf8 parse_a2.py 网页.html 输出.csv
只用标准库 html.parser。输出列：group, number, x_vc_col, y_bw_col, r_ratio_col（印出原文字符串）。
"""
import csv
import sys
from html.parser import HTMLParser


class P(HTMLParser):
    def __init__(self):
        super().__init__()
        self.depth_table = 0
        self.in_target = False
        self.rows = []
        self.cur = None
        self.cell = None
        self.armed = False

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "div" and a.get("id") == "table_body_display_universe-12-00209-t0A2":
            self.armed = True
        if tag == "table" and self.armed and not self.in_target:
            self.in_target = True
            self.depth_table = 1
            return
        if not self.in_target:
            return
        if tag == "table":
            self.depth_table += 1
        if tag == "tr":
            self.cur = []
        if tag in ("td", "th"):
            self.cell = []

    def handle_endtag(self, tag):
        if not self.in_target:
            return
        if tag in ("td", "th") and self.cell is not None:
            self.cur.append("".join(self.cell).replace("\xa0", " ").strip())
            self.cell = None
        elif tag == "tr" and self.cur is not None:
            self.rows.append(self.cur)
            self.cur = None
        elif tag == "table":
            self.depth_table -= 1
            if self.depth_table == 0:
                self.in_target = False
                self.armed = False

    def handle_data(self, data):
        if self.in_target and self.cell is not None:
            self.cell.append(data)


def main():
    p = P()
    p.feed(open(sys.argv[1], encoding="utf-8").read())
    group = None
    out = []
    header = None
    for r in p.rows:
        if header is None:
            header = [" ".join(c.split()) for c in r]
            continue
        if len(r) == 1:
            group = r[0]
            continue
        assert len(r) == 8, r
        out.append([group, r[0], r[4], r[5], r[6], r[1], r[2], r[3], r[7]])
    print("表头：", header)
    with open(sys.argv[2], "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["group", "number", "x_vc_col", "y_bw_col", "r_ratio_col", "s_peak", "e_norm", "snr", "alpha_app"])
        w.writerows(out)
    from collections import Counter
    print("行数", len(out), Counter(o[0] for o in out))


if __name__ == "__main__":
    main()
