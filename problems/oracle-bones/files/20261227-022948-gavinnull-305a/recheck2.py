"""第二轮复核补充（审稿后加）。在仓库根目录运行：python3 problems/oracle-bones/files/20261227-022948-gavinnull-305a/recheck2.py 输出.json
(1) 每组 1 条：按 inj1 实际改动的字数（±1 处界内且原本可辨认的字，0/1/2 个）分层，比较 U 与 inj1；
(2) 每组 2 条：按两条题干各自的 I1 分层（两条都 I1<2、其中不含两条都 I1=0 的题、两条都 I1=2），整群区间同 breakage.py。
"""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import breakage as B

R = B.R
made = []
_orig = R.make


def _make(*a, **k):
    res = _orig(*a, **k)
    made.append(res)
    return res


def changed(line, i):
    return sum(0 <= i + d < len(line) and line[i + d] != "□" for d in (-1, 1))


def rate(v, key):
    return {"n": len(v), "chars": len({r["char"] for r in v}),
            key: round(100 * sum(r[key] for r in v) / len(v), 2) if v else None}


def main(path):
    R.make = _make
    data = B.questions()
    R.make = _orig
    keys = [(n, d, s) for d in (True, False) for s in (1, 2) for n in (1, 2)]
    for key, (qs, _, _) in zip(keys, made):
        for r, q in zip(data[key][0], qs):
            r["chg"] = sum(changed(l, i) for l, i in q["given"])
            r["each"] = sorted(B.i1(l, i) for l, i in q["given"])
    out = {}
    for dec in (True, False):
        one = data[(1, dec, 1)][0] + data[(2, dec, 1)][0]
        two = data[(1, dec, 2)][0] + data[(2, dec, 2)][0]
        o = {"size1_by_changed": {}}
        for k in (0, 1, 2):
            v = [r for r in one if r["chg"] == k]
            o["size1_by_changed"][str(k)] = {**rate(v, "U"), "inj1": rate(v, "inj1")["inj1"],
                                             "inj1_minus_U": B.boot_paired(v, "inj1", "U") if v else None}
        both_low = lambda r: max(r["each"]) < 2
        both_low_not0 = lambda r: max(r["each"]) < 2 and r["I1"] > 0
        both_ok = lambda r: min(r["each"]) == 2
        o["size2"] = {
            "both_stems_I1_lt2": rate([r for r in two if both_low(r)], "U"),
            "both_stems_I1_lt2_excl_sum0": rate([r for r in two if both_low_not0(r)], "U"),
            "both_stems_I1_2": rate([r for r in two if both_ok(r)], "U"),
            "at_least_one_stem_I1_lt2": rate([r for r in two if not both_ok(r)], "U"),
            "diff_both_lt2_minus_both_2": B.boot_diff(two, both_low, both_ok),
            "diff_both_lt2_excl_sum0_minus_both_2": B.boot_diff(two, both_low_not0, both_ok),
        }
        out["dec" if dec else "undec"] = o
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    if os.environ.get("PYTHONHASHSEED") != "0":
        os.environ["PYTHONHASHSEED"] = "0"
        os.execv(sys.executable, [sys.executable] + sys.argv)
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1])
