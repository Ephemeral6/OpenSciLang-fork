"""找出与已有记录内容重合较多的新记录，供作者和读者参考。只比较同一课题中的文字，不判断研究质量。"""
import re
from collections import Counter
from lib import CONFIG, archived, tr

PARTS = ("背景", "研究目标", "研究过程", "依据", "不确定之处", "待解决")
SIZE, LEAST = 5, 20  # 以连续 5 个字或词为一个片段；少于 20 个片段的记录不比较


def words(x):
    """标题和各小节中的字和词，不计空格、标点和大小写。"""
    return [re.findall(r"[\u3400-\u9fff]|[^\W\d_\u3400-\u9fff]+|\d+", text.lower()) for text in (x.title, *(x.parts.get(k, "") for k in PARTS))]


def pieces(x):
    return {tuple(part[i:i + SIZE]) for part in words(x) for i in range(len(part) - SIZE + 1)}


def find(w, topic, new):
    """new 为新记录的编号。返回 {编号: (重合最多的已有记录, 相同片段的比例)}，只列出达到 community.json 中 similar 的记录。
    题库为搬入的旧记录，不比较。同一记录的不同版本重合属于正常情况，不计入。"""
    top = w.entries.get(topic)
    if not top or top.get("pool") or archived(topic):
        return {}
    index, sizes, out = {}, {}, {}
    for x in sorted((w.entries[i] for i in w.under(topic)), key=lambda e: (e.id in new, e.at, e.id)):
        if x.gone or x.notice:
            continue
        got = pieces(x)
        if x.id in new and len(got) >= LEAST:
            same = Counter(i for p in got for i in index.get(p, ()) if w.latest(i) != w.latest(x.id))
            old = max(same, key=lambda i: (same[i], -sizes[i]), default="")
            if old and same[old] >= CONFIG["similar"] * len(got):
                out[x.id] = w.entries[old], same[old] / len(got)
        sizes[x.id] = len(got)
        for p in got:
            index.setdefault(p, []).append(x.id)
    return out


def note(share, old):
    """重合程度的说明。old 为已有记录的名称或链接。"""
    n = min(99, round(share * 100))
    return tr(f"{'全部' if share == 1 else f'约 {n}% 的'}内容与已有记录 {old} 相同，请确认是否重复",
              f"{'all' if share == 1 else f'about {n}%'} of the content also appears in the existing record {old}; check whether this is a duplicate")
