"""Standard-library check of the released summaries, no Gaia data needed.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import csv
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def check(out, files):
    parent = files / "wide-rv-bounds"

    def table(name):
        return read(out / (name + ".csv"))

    def index(name):
        rows = table(name)
        ans = {int(r["row1"]): r for r in rows}
        require(len(rows) == len(ans), name)
        return ans

    def total(rows, k):
        return sum(int(r[k]) for r in rows)

    def positive(rows, k):
        return sum(int(r[k]) > 0 for r in rows if r[k])

    def only(rows, **match):
        chosen = [r for r in rows if all(r[k] == str(v) for k, v in match.items())]
        require(len(chosen) == 1, str(match))
        return chosen[0]

    amps, path = table("amplitudes"), table("profiles")
    require(len(amps) == 4 and len(path) >= 6, "amplitude summary")
    require(float(only(amps, row1=1580247, test="first")["k_min"]) > 5.4, "SB1 counterexample")
    curves = {}
    for label in ["first", "matched_first", "paired"]:
        v = [(float(x["alpha"]), float(x["k"])) for x in path if x["test"] == label]
        slopes = [(b[1] - a[1]) / (b[0] - a[0]) for a, b in zip(v, v[1:])]
        require(
            v == sorted(v)
            and v[0][0] == 0
            and v[-1][0] == 2
            and all(a < b for a, b in zip(slopes, slopes[1:])),
            "convex profile",
        )
        r = only(amps, row1=1641997, test=label)
        require(min((k, a) for a, k in v) == (float(r["k_min"]), float(r["alpha_min"])), "min")
        knots = [(a, k, b, l) for (a, k), (b, l) in zip(v, v[1:])]
        for a, k, b, l in knots:
            if a <= 1 <= b:
                require(
                    abs(k + (l - k) * (1 - a) / (b - a) - float(r["k_one"])) < 1e-6, "alpha=1"
                )
        for target in (3, 5):
            cuts = [
                a + (target - k) * (b - a) / (l - k)
                for a, k, b, l in knots
                if (k - target) * (l - target) < 0
            ]
            expected = [
                float(r[col + str(target)]) for col in ("low", "high") if r[col + str(target)]
            ]
            require(
                len(cuts) == len(expected)
                and all(abs(a - b) < 1e-6 for a, b in zip(cuts, expected)),
                "amplitude range",
            )
        curves[label] = v
    require(curves["first"] == curves["matched_first"], "same first-star curve")
    print("Amplitude envelopes and k=3,5 intervals checked")
    joint = table("joint")
    claim = json.loads((HERE / "claim.json").read_text(encoding="utf-8"))
    checksum = hashlib.sha256((out / "joint.csv").read_bytes()).hexdigest()
    require(checksum in claim["source"]["version"], "joint table digest")
    examples = [q for q in claim["cases"] if q["kind"] == "example"]
    require(len(joint) == len(examples) == 5, "claim examples")
    for row, case in zip(joint, examples):
        fields = "al ah bl bh cl ch".split()
        a, b, c, d, e, f = [Q(row[field]) for field in fields]
        feasible = a <= b and e <= f and max(c, a + e) <= min(d, b + f)
        require(case["inputs"] == {name: row[name] for name in fields}, "claim inputs")
        require(case["expected"] == feasible == bool(int(row["joint"])), "joint feasibility")
    prev, limits = [read(parent / (k + ".csv")) for k in ("both_releases", "differential")]
    cuts = {int(r["row1"]): float(r["Dmax"]) for r in limits}
    cases, old, new, five = set(), set(), set(), set()
    for r in prev:
        j = int(r["row1"])
        x, h, y, g, m = map(
            float, (r["delta3"], r["half3"], r["delta4single"], r["half4single"], r["motion"])
        )
        if abs(x) > h + cuts[j]:
            old.add(j)
        if abs(y) > g + cuts[j]:
            new.add(j)
        if abs(x - y) > h + g + m:
            cases.add(j)
        if abs(x - y) > (h + g - 2) * 5 / 3 + 2 + m:
            five.add(j)
    require(
        (len(limits), len(prev), len(cases), len(five), len(old), len(new))
        == (2807, 2257, 12, 4, 28, 13),
        "release comparison",
    )
    require(cases <= old and cases & new == {1469460}, "conflict overlap")
    pairs, contrast = index("pairs"), index("contrasts")
    require(
        pairs.keys() == contrast.keys() == cases | {1641997, 1580247, 888354}, "case selection"
    )
    require({j for j in pairs if contrast[j]["side"]} == cases, "flagged cases")
    for j in pairs:
        r = contrast[j]
        require(abs(cuts[j] - float(r["D0"])) < 1e-6, "narrow bound")
        if r["c3"]:
            x, y, h, g = [float(r[z]) for z in ("c3", "c4s", "H3", "H4s")]
            for k, group in [(3, cases), (5, five)]:
                e = abs(x - y) - (h + g - 2) * k / 3 - 2 - float(pairs[j]["J"])
                require(
                    (e > 0) == (j in group) and abs(e - float(r["slack" + str(k)])) < 2e-6,
                    "pair margins",
                )
    stars = table("stars")
    require(len({(r["row1"], r["star"]) for r in stars}) == len(stars) == 30, "star keys")
    require(
        (
            total(stars, "records"),
            total(stars, "valid"),
            total(pairs.values(), "common"),
            total(pairs.values(), "matched"),
        )
        == (974, 508, 429, 94),
        "coverage",
    )
    for rows, field, keys in [
        (stars, "valid", ("drop3", "drop5")),
        (pairs.values(), "matched", ("gate3", "gate5")),
    ]:
        for r in rows:
            n = int(r[field])
            if not n:
                require(all(not r[k] for k in (*keys, "kmin")), "missingness")
                continue
            a, b = (int(r[k]) for k in keys)
            require(0 <= b <= a <= n, "monotonicity")
            require(
                all((float(r["kmin"]) > k) == (u > 0) for k, u in [(3, a), (5, b)]), "k threshold"
            )
    marked = [r for r in stars if r["flagged"] == "1"]
    partners = [r for r in stars if r["flagged"] == "0" and int(r["row1"]) in cases]
    require(all(contrast[int(r["row1"])]["side"] == r["star"] for r in marked), "side")
    require(
        [total(marked, k) for k in ("records", "valid", "bit9", "bit11")] == [370, 95, 201, 72],
        "missingness flags",
    )
    require(
        [positive(marked, k) for k in ("valid", "drop5", "kept_drop5")] == [6, 6, 5]
        and (total(partners, "valid"), positive(partners, "valid"), positive(partners, "drop5"))
        == (249, 11, 0),
        "constant tests",
    )
    active = [pairs[j] for j in cases if int(pairs[j]["matched"])]
    require(
        len(active) == 6
        and total(active, "matched") == 55
        and positive(active, "gate5") == 6
        and positive(active, "kept_gate5") == 5,
        "joint test",
    )
    print(
        "DR3/DR4: 12/2257 conflicts (4 at k=5). Flagged: 95/370 valid, 6/6 testable fail at k=5."
    )
    print(
        "Companions: 249/350 valid, 0/11 testable fail. Matched differences: 6/6 fail, 5/6 after flags."
    )

    orb = index("orbits")
    require(
        [(int(orb[j]["within3"]), int(orb[j]["drop3_rest"])) for j in (1641997, 1580247)]
        == [(37, 1), (15, 2)]
        and not int(pairs[1580247]["matched"]),
        "SB1",
    )
    scale = table("scales")
    paired = only(amps, row1=1641997, test="paired")
    require(len(scale) == 6, "scale count")
    for j, ref in orb.items():
        a = only(amps, row1=j, test="first")
        require(
            a["n"] == ref["valid"] and abs(float(a["k_one"]) - float(ref["kmin_rest"])) < 1e-6,
            "single-star fixed amplitude",
        )
    for k in (3, 5):
        for alpha in (-1, 0, 1):
            row = only(scale, k=k, alpha=alpha)
            require(row["row1"] == paired["row1"] and row["matched"] == paired["n"], "RVS count")
            for end in ("low", "high"):
                require(
                    abs(float(row["alpha_" + end]) - float(paired[end + str(k)])) < 1e-6,
                    "scale interval mismatch",
                )
            if alpha in (0, 1):
                expected_k = float(paired["k_one"]) if alpha else curves["paired"][0][1]
                require(abs(float(row["kmin"]) - expected_k) < 1e-6, "fixed amplitude")
            require((int(row["drop"]) == 0) == (float(row["kmin"]) <= k), "feasible")
    require([int(only(scale, k=3, alpha=a)["drop"]) for a in (-1, 0, 1)] == [29, 20, 0], "sign")
    r = only(scale, k=3, alpha=1)
    require(
        0
        < float(r["omit_low"])
        <= float(r["alpha_low"])
        < 1
        < float(r["alpha_high"])
        <= float(r["omit_high"])
        and float(r["low"]) <= 0 <= float(r["high"]),
        "alpha range",
    )
    print(
        "1641997: 32 matched, deletes 29/20/0 for -1/0/+1. alpha:",
        r["alpha_low"],
        r["alpha_high"],
    )
    print("1580247: no paired velocity. 888354: 7 matched, k_min", pairs[888354]["kmin"])

    peaks = table("peaks")
    for mask in ("full", "noCa"):
        records = [r for r in peaks if r["mask"] == mask and r["aligned"] == "0"]
        refs = [float(r["ref_abs_diff"]) for r in records if r["reference"] == "1"]
        require(
            len(records) == 30 and total(records, "n_all") == 970 and len(refs) == 9, "spectra"
        )
        target = [r for r in records if r["near4_all"]]
        near = [total(target, "near4_" + x) for x in ("all", "early", "late", "plain")]
        require(
            len(target) == 12 and near == ([12, 9, 12, 9] if mask == "full" else [10, 8, 9, 6]),
            "archive proximity",
        )
        print(
            mask,
            "nearer DR4 (all/early/late/no deblending):",
            near,
            "reference median/max abs. offset:",
            median(refs),
            max(refs),
        )
    core = table("cores")
    a = only(core, row1=1469460, star=2, centre="partner", group="all")
    b = only(core, row1=888354, star=2, centre="partner", group="all")
    require(
        float(a["omit_min"]) > 0
        and float(b["omit_min"]) < 0 < float(b["omit_max"])
        and all(float(r["mean"]) < 0 for r in core if r["centre"] == "reference"),
        "core controls",
    )
    calcium = table("calcium")
    require(
        int(only(calcium, row1=1469460, star=2, group="all")["range_kms"]) == 92,
        "line disagreement",
    )
    print("1469460: core-shoulders", a["mean"], "vs 888354:", b["mean"])
    for r in table("tracking"):
        if r["source"] == "SB1":
            require(
                float(r["gain"]) > max(1.0, float(r["reverse"]))
                and float(r["omit_spectrum_low"]) > 1,
                "SB1 reversal",
            )
        if r["source"] == "full":
            require(
                float(r["gain"]) < 1
                and r["n"] == "61"
                and float(r["omit_rv_low"]) < 1 < float(r["omit_rv_high"])
                and float(r["omit_spectrum_low"]) < 1 < float(r["omit_spectrum_high"]),
                "withheld spectra",
            )
    scans = table("scans")
    require(
        [int(only(scans, window=s)["n"]) for s in ("full", "early", "late")] == [133, 74, 59],
        "time splits",
    )
    require(float(only(scans, window="early")["frozen_Q"]) < 0, "failed transfer")
    for r in scans:
        require(float(r["R2"]) >= float(r["coarse_R2"]) > float(r["runner_R2"]), "peak order")
        print("G2", r["window"], "period (d)", r["peak_d"], "R2", r["R2"], "Q", r["frozen_Q"])
    tests = table("period_tests")
    require(
        only(tests, series="RV2", frequency_from="full")["n"] == "8"
        and float(only(tests, series="G1", frequency_from="full")["R2"]) < 0.01,
        "controls",
    )
    print(
        "G2 within groups R2:",
        only(table("runs"), series="G2", gap_d="1.0")["partial_R2"],
        "phase shift (cycles):",
        table("anchor")[0]["shift_cycles"],
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path, nargs="?", default=HERE)
    p.add_argument("--files", type=Path, default=HERE.parent)
    a = p.parse_args()
    check(a.output, a.files)
