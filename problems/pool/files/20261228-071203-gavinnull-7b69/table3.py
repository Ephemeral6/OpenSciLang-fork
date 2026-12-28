# Extract Table 3 of Zhang, She, Xiao (2023), Front. Earth Sci. 11:1180636,
# from the publisher's full-text HTML and print the 45-degree column of Table 3.
# Usage: python -I table3.py article.html
# article.html: https://www.frontiersin.org/journals/earth-science/articles/10.3389/feart.2023.1180636/full
import html, re, sys

def text(x):
    x = re.sub(r"<[^>]+>", " ", x)
    return re.sub(r"\s+", " ", html.unescape(x)).strip()

def grid(table):
    rows, pending = [], {}          # pending[col] = (remaining rows, text) for rowspan cells
    for tr in re.findall(r"<tr.*?</tr>", table, flags=re.S):
        cells = re.findall(r"<t[hd]([^>]*)>(.*?)</t[hd]>", tr, flags=re.S)
        row, col = [], 0
        while cells or col in pending:
            if col in pending:
                n, t = pending[col]
                row.append(t)
                if n > 1: pending[col] = (n - 1, t)
                else: del pending[col]
            else:
                attrs, body = cells.pop(0)
                t = text(body)
                m = re.search(r'rowspan="(\d+)"', attrs)
                if m and int(m.group(1)) > 1: pending[col] = (int(m.group(1)) - 1, t)
                row.append(t)
            col += 1
        rows.append(row)
    return rows

page = open(sys.argv[1], encoding="utf-8", errors="replace").read()
tables = re.findall(r"<table.*?</table>", page, flags=re.S)
t3 = grid(tables[2])
header = t3[0]
col45 = header.index("45")
print("Table 3 header:", header)
for row in t3[1:]:
    print(f"2b = {row[0]} mm | alpha = 45 deg | {row[col45]}")
