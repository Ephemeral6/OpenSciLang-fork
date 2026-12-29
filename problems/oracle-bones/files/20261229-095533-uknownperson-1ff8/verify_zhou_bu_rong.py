"""Independent verification of oracle-bones/zhou-bu-rong.
Run from repository root:
  python problems/oracle-bones/files/20261229-095533-uknownperson-1ff8/verify_zhou_bu_rong.py
Does not import or execute compare.py. No local paths.
"""
import collections
import csv
import json
from pathlib import Path


def main() -> None:
    root = Path(".")
    corpus_path = root / "problems" / "oracle-bones" / "data" / "corpus.json"
    boxes_path = root / "problems" / "oracle-bones" / "files" / "zhou-bu-rong" / "boxes.tsv"

    with corpus_path.open(encoding="utf-8") as f:
        corpus = json.load(f)

    assert len(corpus) == 10077
    zhou_total = 0
    zhou_pieces = set()
    zhou_bu = []
    bu_rong = []
    fu_rong = []
    four_seqs = collections.defaultdict(set)
    has_zy = collections.defaultdict(set)
    has_zxy = collections.defaultdict(set)
    has_zby = collections.defaultdict(set)
    by_id = {}

    for pid, lines in corpus:
        by_id[pid] = lines
        for li, toks in enumerate(lines, 1):
            for i, t in enumerate(toks):
                if t == "帚":
                    zhou_total += 1
                    zhou_pieces.add(pid)
                    if i + 1 < len(toks):
                        t1 = toks[i + 1]
                        has_zy[t1].add(pid)
                        if t1 == "不":
                            zhou_bu.append((pid, li, i + 1, "".join(toks)))
                            if i + 2 < len(toks):
                                has_zby[toks[i + 2]].add(pid)
                        if i + 2 < len(toks):
                            t2 = toks[i + 2]
                            has_zxy[(t1, t2)].add(pid)
                            if t2 == "不" and i + 3 < len(toks):
                                four_seqs[(t1, toks[i + 3])].add(pid)
                if t == "不" and i + 1 < len(toks) and toks[i + 1] == "戎":
                    bu_rong.append((pid, li, i + 1, "".join(toks)))
                if t == "弗" and i + 1 < len(toks) and toks[i + 1] == "戎":
                    fu_rong.append((pid, li, i + 1, "".join(toks)))

    assert zhou_total == 178 and len(zhou_pieces) == 165
    assert [x[0] for x in zhou_bu] == ["H2835", "H7007"]
    assert sorted(x[0] for x in bu_rong) == ["H7007", "H7760"]
    assert sorted(x[0] for x in fu_rong) == ["H6996", "H7008"]
    assert "H7001" not in by_id
    assert len(four_seqs) == 5
    all4 = [(x, y) for (x, y) in sorted(four_seqs) if has_zy[y] and has_zxy[(x, y)] and has_zby[y]]
    assert all4 == [("好", "往")]
    assert sorted(has_zy["往"]) == ["H2836", "H2837", "H3727"]
    assert sorted(has_zxy[("好", "往")]) == ["H2641", "H2642"]
    assert sorted(has_zby["往"]) == ["H2835"]
    assert sorted(four_seqs[("好", "往")]) == ["H2643"]
    assert "".join(by_id["H7003"][0]) == "羴戎不"
    assert "".join(by_id["H176"][7]) == "貞乎帚擇"
    assert "".join(by_id["H176"][8]) == "貞乎帚好擇"
    assert "貞帚不往" in "".join(by_id["H2643"][0]).replace("好", "")
    print(f"[PASS] corpus.json: 10077 pieces, 帚={zhou_total} in {len(zhou_pieces)} pieces, "
          f"帚不={[x[0] for x in zhou_bu]}, 不戎={len(bu_rong)}, 弗戎={len(fu_rong)}, all4={all4}.")

    # Independent bounding-box classification audit on boxes.tsv
    with boxes_path.open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 62
    zh_ur, zh_below, zb_pos = [], 0, {}
    for r in rows:
        x1, y1, w1, h1 = map(int, r["帚框"].split(","))
        x2, y2, w2, h2 = map(int, r["后一项框"].split(","))
        ur = (x2 >= x1 + w1) and (y2 + h2 <= y1)
        ul = (x2 + w2 <= x1) and (y2 + h2 <= y1)
        above_ov = (y2 + h2 <= y1) and (max(x1, x2) < min(x1 + w1, x2 + w2))
        below_ov = (y2 >= y1 + h1) and (max(x1, x2) < min(x1 + w1, x2 + w2))
        calc = "右上" if ur else ("左上" if ul else ("上方横向有重合" if above_ov else ("下方横向有重合" if below_ov else "其他")))
        assert calc == r["后一项的位置"], f"Mismatch on {r['片号']}: {calc} != {r['后一项的位置']}"
        if r["相邻项"] == "帚好":
            if ur:
                zh_ur.append(r["片号"])
            if below_ov:
                zh_below += 1
        else:
            zb_pos[r["片号"]] = calc
    assert zh_ur == ["H2642", "H17380"] and zh_below == 25
    assert zb_pos == {"H2835": "右上", "H7007": "下方横向有重合"}
    print(f"[PASS] boxes.tsv: 62 rows, 0 mismatches; 帚好 右上={zh_ur}, 下方横向有重合={zh_below}; 帚不={zb_pos}.")
    print("ALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
