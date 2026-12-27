"""复核补充（审稿后加）：每组 1 条时的稳健性检验。在仓库根目录运行：python3 recheck.py 输出.json
(1) 题干按“目标字 + 同一条题干”成簇的同字内置换；(2) I1=0 层正确率的整群区间；(3) 只保留至少有一条 I1=2 用例的字；
(4) I1=0 题中正确组 I1 的分布，以及目标字全部用例 I1=0 的题数；(5) 取第一个最大值的计分；(6) 题干恰为 □◎□ 的题。
"""
import sys, json, random, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import breakage as B

R = B.R
made = []
_orig = R.make


def _make(*a, **k):
    res = _orig(*a, **k)
    made.append(res)
    return res


def boot_rate(recs, key="U", seed=7):
    by = {}
    for r in recs:
        by.setdefault(r["char"], []).append(r)
    chars = sorted(by)
    f = lambda s: 100 * sum(r[key] for c in s for r in by[c]) / sum(len(by[c]) for c in s)
    rng = random.Random(seed)
    v = sorted(f([rng.choice(chars) for _ in chars]) for _ in range(B.BOOT))
    return [round(f(chars), 2), round(v[int(0.025 * B.BOOT)], 2), round(v[int(0.975 * B.BOOT) - 1], 2)]


def perm_stem(recs, reps=B.BOOT, seed=11):
    """同一目标字内，按不同题干（首次出现顺序）置换 I1 标签；同一题干重复出现时共用一个标签。"""
    def diff(lab):
        a = [r["U"] for r, x in zip(recs, lab) if x == 0]
        b = [r["U"] for r, x in zip(recs, lab) if x == 2]
        return 100 * (sum(a) / len(a) - sum(b) / len(b))
    obs_lab = [r["I1"] for r in recs]
    obs = diff(obs_lab)
    chars = {}
    for k, r in enumerate(recs):
        chars.setdefault(r["char"], {}).setdefault(r["stem"], []).append(k)
    rng = random.Random(seed)
    vals = []
    for _ in range(reps):
        lab = list(obs_lab)
        for stems in chars.values():
            keys = list(stems)
            sub = [obs_lab[stems[s][0]] for s in keys]
            rng.shuffle(sub)
            for s, x in zip(keys, sub):
                for k in stems[s]:
                    lab[k] = x
        vals.append(diff(lab))
    vals.sort()
    i0 = [r for r in recs if r["I1"] == 0]
    return {"observed": round(obs, 2), "q025": round(vals[int(0.025 * reps)], 2), "median": round(vals[reps // 2], 2),
            "q975": round(vals[int(0.975 * reps)], 2), "p_le_obs": round(sum(v <= obs + B.EPS for v in vals) / reps, 4),
            "I1_0_questions": len(i0), "I1_0_distinct_char_stem": len({(r["char"], r["stem"]) for r in i0})}


def main(path):
    R.make = _make
    data = B.questions()
    R.make = _orig
    keys = [(n, d, s) for d in (True, False) for s in (1, 2) for n in (1, 2)]
    for key, (qs, _, _) in zip(keys, made):
        for r, q in zip(data[key][0], qs):
            r["stem"] = tuple(("".join(l), i) for l, i in q["given"])
    out = {}
    for dec in (True, False):
        occ = R.examples(dec)
        has2 = {c for c, rows in occ.items() if any(B.i1(l, l.index("◎")) == 2 for _, l, _ in rows)}
        all0 = {c for c, rows in occ.items() if all(B.i1(l, l.index("◎")) == 0 for _, l, _ in rows)}
        recs = data[(1, dec, 1)][0] + data[(2, dec, 1)][0]
        i0 = [r for r in recs if r["I1"] == 0]
        sub = [r for r in recs if r["char"] in has2]
        tri = [r for r in recs if r["stem"] == (("□◎□", 1),)]
        out["dec" if dec else "undec"] = {
            "perm_within_char_stem": perm_stem(recs),
            "rate_U_I1_0": boot_rate(i0),
            "rate_U_I1_2": boot_rate([r for r in recs if r["I1"] == 2]),
            "first_max_by_I1": B.strata(recs, lambda r: r["I1"], keys=("first", "U")),
            "chars_with_an_I1_2_example": {"n": len(sub), "chars": len({r["char"] for r in sub}),
                                           "diff_U_I1_0_minus_2": B.boot_diff(sub, lambda r: r["I1"] == 0, lambda r: r["I1"] == 2)},
            "I1_0_by_correct_I1": {str(k): sum(r["I1c"] == k for r in i0) for k in (0, 1, 2)},
            "I1_0_from_char_all_examples_I1_0": sum(r["char"] in all0 for r in i0),
            "stem_exactly_box_hidden_box": {"n": len(tri), "U_sum": round(sum(r["U"] for r in tri), 3),
                                            "U": round(100 * sum(r["U"] for r in tri) / len(tri), 2) if tri else None},
        }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print(json.dumps(out, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    if os.environ.get("PYTHONHASHSEED") != "0":
        os.environ["PYTHONHASHSEED"] = "0"
        os.execv(sys.executable, [sys.executable] + sys.argv)
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1])
