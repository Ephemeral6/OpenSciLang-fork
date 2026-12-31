"""Deterministic Hard Judge for Monarch Cross-Year Migration Front Dynamics."""
import argparse
import datetime
import importlib.util
import json
import random
from collections import defaultdict
from pathlib import Path
import numpy as np

ENV_DIR = Path(__file__).resolve().parent


def load_module(path: Path):
    spec = importlib.util.spec_from_file_location("candidate_heuristic", str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def to_doy(y, m, d):
    try:
        return datetime.date(int(y), int(m), int(d)).timetuple().tm_yday
    except Exception:
        return None


def lon_band(lon):
    if lon > -82.0:
        return "east_coast"
    if lon >= -92.0:
        return "midwest"
    return "plains_texas"


def build_weekly_targets(records):
    # 1-degree spatial deduplication per (year, week, band)
    buckets = defaultdict(set)
    for r in records:
        doy = to_doy(r["year"], r["month"], r["day"])
        if doy is None:
            continue
        season = "spring" if r["month"] in (3, 4, 5, 6) else ("fall" if r["month"] in (8, 9, 10, 11) else None)
        if season is None:
            continue
        band = lon_band(r["lon"])
        week = doy // 7
        cell = (round(r["lat"]), round(r["lon"]))
        buckets[(season, band, week)].add(cell)

    targets = []
    for (season, band, week), cells in sorted(buckets.items()):
        if len(cells) < 5:
            continue
        lats = [c[0] for c in cells]
        targets.append({
            "season": season,
            "band": band,
            "doy": week * 7 + 3,
            "true_lat": float(np.median(lats)),
            "n_cells": len(cells),
        })
    return targets


def eval_targets(model, targets):
    errs = []
    by_band = defaultdict(list)
    by_season = defaultdict(list)
    for t in targets:
        pred = float(model.predict_latitude(t["doy"], t["band"], t["season"]))
        e = abs(pred - t["true_lat"])
        errs.append(e)
        by_band[t["band"]].append(e)
        by_season[t["season"]].append(e)
    overall = float(np.mean(errs))
    band_maes = {k: round(float(np.mean(v)), 4) for k, v in sorted(by_band.items())}
    season_maes = {k: round(float(np.mean(v)), 4) for k, v in sorted(by_season.items())}
    worst_band = max(band_maes.values()) if band_maes else overall
    return overall, worst_band, band_maes, season_maes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", required=True)
    ap.add_argument("--split", choices=["dev", "blind_test"], default="dev")
    ap.add_argument("--replay-out", default=None)
    args = ap.parse_args()

    train = json.loads((ENV_DIR / "data" / "train" / "records.json").read_text(encoding="utf-8"))
    eval_rec = json.loads((ENV_DIR / "data" / f"{args.split}.json").read_text(encoding="utf-8"))

    mod = load_module(Path(args.candidate))
    model = mod.MonarchNavigator()
    model.fit(train)

    targets = build_weekly_targets(eval_rec)
    overall, worst_band, band_maes, season_maes = eval_targets(model, targets)

    # Date-shuffled negative control
    rng = random.Random(20261231 if args.split == "dev" else 20270101)
    shuf_targets = [dict(t) for t in targets]
    doys = [t["doy"] for t in shuf_targets]
    rng.shuffle(doys)
    for t, d in zip(shuf_targets, doys):
        t["doy"] = d
    null_overall, _, _, _ = eval_targets(model, shuf_targets)

    gap = round(null_overall - overall, 4)
    score = round(overall + 0.25 * worst_band, 5)
    passed_gates = (gap >= 1.5) and (overall < 8.0)

    out = {
        "score": score,
        "passed_gates": passed_gates,
        "diagnostics": {
            "split": args.split,
            "n_weekly_targets": len(targets),
            "overall_mae_deg": round(overall, 4),
            "worst_band_mae_deg": round(worst_band, 4),
            "null_shuffled_mae_deg": round(null_overall, 4),
            "signal_gap_deg": gap,
            "band_maes": band_maes,
            "season_maes": season_maes,
        },
    }

    if args.replay_out and args.split == "dev":
        worst = []
        for t in targets:
            pred = float(model.predict_latitude(t["doy"], t["band"], t["season"]))
            worst.append((abs(pred - t["true_lat"]), t["season"], t["band"], t["doy"], t["true_lat"], pred, t["n_cells"]))
        worst.sort(reverse=True)
        lines = [
            f"# Monarch Migration Failure Replay (dev score={score:.4f}, overall_mae={overall:.4f} deg, worst_band={worst_band:.4f} deg, null_mae={null_overall:.4f} deg)",
            "",
            f"## Corridor MAEs: {band_maes}",
            f"## Season MAEs: {season_maes}",
            "",
            "## Top 15 Worst Weekly Front Errors (degrees latitude)",
        ]
        for err, s, b, doy, tr, pr, nc in worst[:15]:
            lines.append(f"- {s:6s} | {b:12s} | DOY={doy:3d} | true={tr:5.2f}N | pred={pr:5.2f}N | err={err:5.2f} deg (cells={nc})")
        Path(args.replay_out).write_text("\n".join(lines), encoding="utf-8")

    print(json.dumps(out, ensure_ascii=False))


if __name__ == "__main__":
    main()
