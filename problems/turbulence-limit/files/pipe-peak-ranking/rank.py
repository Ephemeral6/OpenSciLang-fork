"""Affine prediction contrasts on the B-E fit, F and G scored afterwards.
Run from this file's directory with Python 3 and NumPy.
"""
from itertools import product
import csv
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
CASES = "BCDEFG"


def rows(name):
    with (HERE.parent/name).open() as src:
        return list(csv.DictReader(src))


def save(name, rows):
    with (HERE/name).open("w", newline="") as out:
        w = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def weights(re):
    result = []
    for x in (np.log(re), -re**(-.25)):
        t = x[:4]
        a = (t-t.mean())/sum((t-t.mean())**2)
        predict = .25+np.outer(x[4:]-t.mean(), a)
        assert max(abs(predict @ t-x[4:])) < 1e-12
        assert max(abs(predict.sum(axis=1)-1)) < 1e-13
        result.append(np.column_stack((predict, -np.eye(2))))
    return np.array(result)


def direct(re, p):
    errors = []
    for x in (np.log(re), -re**(-.25)):
        X = np.column_stack((np.ones(6), x))
        fit = np.linalg.lstsq(X[:4], p[:4], rcond=None)[0]
        assert fit[1] > 0
        errors.append(X[4:] @ fit-p[4:])
    a, b = errors
    d = abs(a)-abs(b)
    return np.r_[d, d.mean()]


def box(label, re, low, high):
    # Test every corner by independent least-squares refits.
    W = weights(re)
    pts = np.array(list(product(*zip(low, high))))
    mid = (high+low)/2
    wid = (high-low)/2
    E = W @ mid
    gap = abs(W) @ wid
    # Affine residuals cannot cross zero anywhere in the stated box.
    assert np.all(E[0]-gap[0] > 0) and np.all(E[1]+gap[1] < 0), (label, E, gap)
    # Thus absolute-error difference = signed log error + signed quarter error.
    L = W.sum(axis=0)
    L = np.vstack((L, L.mean(axis=0)))
    ctr, radius = L @ mid, abs(L) @ wid
    test = np.array([direct(re, p) for p in pts])
    assert np.max(abs(test-pts @ L.T)) < 2e-12
    assert np.max(abs(test.min(axis=0)-(ctr-radius))) < 2e-12
    assert np.max(abs(test.max(axis=0)-(ctr+radius))) < 2e-12
    result, examples = [], []
    for j, k in enumerate(("F", "G", "mean")):
        result.append(dict(source=label, score=k, low=ctr[j]-radius[j],
                           high=ctr[j]+radius[j], center=ctr[j],
                           radius=radius[j], **dict(zip(CASES, L[j]))))
        for sign in (-1, 1):
            p = mid+sign*np.sign(L[j])*wid
            examples.append(dict(source=label, score=k, edge=sign, delta=direct(re, p)[j],
                                 **dict(zip(CASES, p))))
    return result, examples


def main():
    s = {r["case"]: r for r in rows("pipe-grid-check/scale.csv") if r["family"] == "profile"}
    h = rows("pipe-figure-seven/height.csv")
    def get(d, name):
        return np.array([float(d[k][name]) for k in CASES])
    def height(tol, spacing):
        return {r["case"]: r for r in h if r["spacing"] == spacing and float(r["tolerance"]) == tol}
    re = get(s, "Re_global")
    pv = get(height(.25, "grid"), "profile")
    table = get(height(.25, "grid"), "table")
    W = weights(re)
    for j, values in enumerate([4+np.log(re), 15-20*re**(-.25)]):
        scores = direct(re, values)
        assert np.all(scores*(-1 if j == 0 else 1) > 0)
        assert max(abs(W[j] @ values)) < 1e-12
    results, examples, point = [], [], []
    for label, r, p in [("profile_doc", get(s, "Re_doc_profile"), pv),
                        ("profile_grid", get(s, "inferred"), pv),
                        ("profile_summary", re, pv), ("summary", re, table)]:
        err = weights(r) @ p
        for k, tag in enumerate("FG"):
            point.append(dict(source=label, case=tag, observed=p[k+4],
                              log_error=err[0,k], quarter_error=err[1,k],
                              delta=direct(r, p)[k]))
        print(label, err.flatten(), direct(r, p))
    for tol in (.25, .30, .50):
        for mode, spacing in (("free", "markers"), ("fixed", "grid")):
            d = height(tol, spacing)
            for mask in ("CF", "BCDEFG"):
                vary = np.array([k in mask for k in CASES])
                lo = np.where(vary, get(d, mode+"_low"), table)
                hi = np.where(vary, get(d, mode+"_high"), table)
                label = f"{mode}_{tol}_{mask}"
                a, b = box(label, re, lo, hi)
                print(label, [(round(r["low"], 7), round(r["high"], 7)) for r in a])
                results += a
                examples += b
    # Shared vertical calibration. In nominal chart units a common positive
    # affine transform rescales both absolute errors equally, preserving rank.
    for tol in (.25, .30, .50):
        d = height(tol, "markers")
        a, b = box(f"shared_{tol}_BCDEFG", re, get(d, "fixed_low"), get(d, "fixed_high"))
        results += a
        examples += b
        print(a[0]["source"], [(round(r["low"], 7), round(r["high"], 7)) for r in a])
    # Concrete sign reversal with common axes and fixed radial spacing:
    # move the three vertices in each series together by less than .25.
    triples = rows("pipe-figure-seven/triple.csv")
    v = []
    for k in CASES:
        g = [r for r in triples if r["case"] == k]
        x, y = [np.array([float(r[col]) for r in g]) for col in ("y_grid", "drawn")]
        a, b, c = np.linalg.solve(np.vander(x, 3), y)
        assert a < 0 and x[0] < -b/(2*a) < x[2] and 5 <= min(x) < max(x) <= 40
        v.append(c-b*b/(4*a))
    shift = np.sign(W[:, 0].sum(axis=0))*.249
    witnesses = []
    for sign in (-1, 1):
        heights = v+sign*shift*14/1328.5
        score = direct(re, heights)
        assert score[0]*sign > 0 and min(score[1:]) > 0
        assert max(abs(direct(re, 3*heights+7)-3*score)) < 1e-12
        print("shift", sign, score)
        for k, p, u in zip(CASES, heights, sign*shift):
            witnesses.append(dict(direction=sign, case=k, shift=u, peak=p, F=score[0],
                                  G=score[1], mean=score[2]))
    save("witness.csv", witnesses)
    save("scores.csv", point)
    save("bounds.csv", results)
    save("extremes.csv", examples)


if __name__ == "__main__":
    main()
