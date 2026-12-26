"""Select the fixed pairs, verify catalogue joins and check private inputs.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0. No network access here.
"""

import csv
import hashlib
import io
import math
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
# This research uses one case named by the preceding article outside the two sets.
PHOTO = 888354
TIME_CUT = 2705.0
SID = "source_id"
TID = "transit_id"

# Key, TAP table or DataLink product, requested projection.
FIELDS = {
    "edge": (
        "gaiadr4.dr3_neighbourhood",
        "dr3_source_id source_id magnitude_difference probable_match",
    ),
    "old": (
        "gaiadr3.gaia_source",
        "source_id radial_velocity radial_velocity_error rv_method_used",
    ),
    "main": (
        "gaiadr4.gaia_source",
        "source_id ra dec ref_epoch radial_velocity radial_velocity_error radial_velocity_origin",
    ),
    "single": (
        "gaiadr4.all_source_rvs",
        "source_id radial_velocity_single_is_valid radial_velocity_single "
        "radial_velocity_single_error rv_single_method_used",
    ),
    "orbit": (
        "gaiadr4.nss_two_body_orbit",
        "source_id solution_type period eccentricity t_periastron arg_periastron "
        "semi_amplitude_primary center_of_mass_velocity rv_n_obs_primary "
        "rv_n_good_obs_primary gof velocity_scan_angle_cosine1 velocity_scan_angle_sine1",
    ),
    "rotation": (
        "gaiadr4.vari_rotation_modulation",
        "source_id best_rotation_period best_rotation_period_error num_segments "
        "segments_rotation_period",
    ),
    "epoch": (
        "EPOCH_PARAMETERS_RVS_SINGLE",
        "source_id transit_id obs_time_rv rv_validity_flag rv_invalid_reason "
        "radial_velocity radial_velocity_error outlier_status emission_lines rv_assumed_sb2",
    ),
    "spectrum": (
        "EPOCH_SPECTRUM_RVS",
        "source_id transit_id obs_time_rv is_contaminated normalisation_method "
        "deblended_ccds flux flux_error",
    ),
    "photo": (
        "EPOCH_PHOTOMETRY",
        "source_id transit_id transit_proc_flags g_n_obs g_obs_time g_mag g_flux_error "
        "bp_obs_time bp_mag bp_flux_error rp_obs_time rp_mag rp_flux_error",
    ),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with Path(path).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def unique(rows, key):
    d = {key(r): r for r in rows}
    check(len(d) == len(rows), "duplicate key")
    return d


def by_pair(path):
    return unique(read(path), lambda r: int(r["row1"]))


def write(path, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def canonical(key, rows):
    """Independent of delivery order, ZIP metadata and extra columns."""
    keys = FIELDS[key][1].split()
    s = io.StringIO()
    writer = csv.writer(s, lineterminator="\n")
    writer.writerow(keys)
    writer.writerows(sorted(tuple(r[k] for k in keys) for r in rows))
    return s.getvalue().encode("utf-8")


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def manifest():
    return unique(read(HERE / "inputs.csv"), lambda r: r["subset"])


def verify(key, blob):
    check(digest(blob) == manifest()[key]["sha256"], "input changed: " + key)


def val(t, name):
    v = float(t[name])
    check(math.isfinite(v), name)
    return v


def velocity(t, key="radial_velocity"):
    if t[key] == "":
        check(t[key + "_error"] == "", "partial velocity")
        return None
    a, s = val(t, key), val(t, key + "_error")
    check(s > 0, "nonpositive uncertainty")
    return a, s


def excess(r, k):
    a = abs(val(r, "delta3") - val(r, "delta4single"))
    errors = (val(r, "half3") + val(r, "half4single") - 2) / 3
    return a - k * errors - 2 - val(r, "motion")


@dataclass
class Selection:
    keys: dict
    cases: dict
    flips: set
    previous: dict
    limits: dict
    stars: dict

    def ids(self, key):
        if key == "rotation":
            return {self.keys[PHOTO, 2]}
        if key == "photo":
            return {self.keys[PHOTO, i] for i in (1, 2)}
        return set(self.keys.values())

    def batches(self, key):
        if key not in ("epoch", "spectrum"):
            return [sorted(self.ids(key))]
        core = self.flips | {PHOTO, 1469460}
        other = sorted(set(self.cases) - core)
        return [
            [self.keys[j, i] for j in sorted(core) for i in (1, 2)],
            [self.keys[j, self.cases[j]] for j in other],
            [self.keys[j, 3 - self.cases[j]] for j in other],
        ]


def select(files=HERE.parent):
    # Keep every co-observed pair in the denominator before selecting cases.
    p = Path(files) / "wide-rv-bounds"
    prev = by_pair(p / "both_releases.csv")
    detail = by_pair(p / "differential.csv")
    decisions = by_pair(p / "decisions.csv")
    stars = unique(read(p / "same_star.csv"), lambda r: (int(r["row1"]), int(r["star"])))
    check((len(decisions), len(detail), len(prev)) == (4762, 2807, 2257), "parent denominators")
    check(set(prev) <= set(detail) <= set(decisions), "parent join")
    for k in (3, 5):
        for r in prev.values():
            g = excess(r, k)
            check(abs(g) > 1e-5 and (g > 0) == bool(int(r["conflict" + str(k)])), "borderline")
    cases = {}
    for j, r in prev.items():
        if excess(r, 3) > 0:
            flagged = [i for i in (1, 2) if val(stars[j, i], "residual3") > 0]
            check(len(flagged) == 1, "unexpected single-star split")
            cases[j] = flagged[0]
    flips = {
        j
        for j, r in decisions.items()
        if r["main"] in ("Z", "W") and r["single"] in ("F", "M", "D", "S")
    }
    check(len(cases) == 12 and flips == {1580247, 1641997}, "selection changed")
    take = set(cases) | flips | {PHOTO}
    check(len(take) == 15 and 1469460 in cases, "cases changed")
    sample = by_pair(Path(files) / "wide-orbit-feasibility" / "sample.csv")
    original = by_pair(Path(files) / "wide-high-acc" / "pairs.csv")
    check(set(original) == set(sample) == set(decisions), "original pairs")
    ids = {}
    for j in sorted(take):
        for k in ("source_id1", "source_id2", "bin_au"):
            check(original[j][k] == sample[j][k], "pair order")
        for i in (1, 2):
            ids[j, i] = int(sample[j]["source_id" + str(i)])
    check(len(set(ids.values())) == 30, "target keys")
    return Selection(ids, cases, flips, prev, detail, {j: sample[j] for j in take})


def separation(s, i, r):
    # Tangent-plane propagation J2016.0 to J2017.5, normalized in ICRS.
    a, d = (math.radians(val(s, k + str(i))) for k in ("ra", "dec"))
    b, g = (math.radians(val(r, k)) for k in ("ra", "dec"))
    c, h, u, v = math.cos(a), math.sin(a), math.cos(d), math.sin(d)
    scale = 648000000 / math.pi
    x, y = [1.5 * val(s, k + str(i)) / scale for k in ("pmra", "pmdec")]
    p = (u * c - x * h - y * v * c, u * h + x * c - y * v * h, v + y * u)
    q = (math.cos(g) * math.cos(b), math.cos(g) * math.sin(b), math.sin(g))
    return scale * math.dist([a / math.hypot(*p) for a in p], q)  # chord


def load(folder, files=HERE.parent):
    sel = select(files)
    subsets = {}
    for name in FIELDS:
        path = Path(folder) / (name + ".csv")
        rows = read(path)
        verify(name, canonical(name, rows))
        check(len(rows) == int(manifest()[name]["n"]), name)
        check({int(r[SID]) for r in rows} <= sel.ids(name), name)
        if name in ("epoch", "spectrum", "photo"):
            subsets[name] = unique(rows, lambda r: (int(r[SID]), int(r[TID])))
        else:
            subsets[name] = unique(rows, lambda r: int(r[SID]))
    t = subsets
    check(t["epoch"].keys() == t["spectrum"].keys(), "epoch join")
    times = [val(v, "obs_time_rv") for v in t["epoch"].values()]
    check(max(times + [2739.375]) - min(times + [2191.5]) < 6 * 365.25, "time span")
    check(t["orbit"].keys() == {sel.keys[j, 1] for j in sel.flips}, "SB1 set")
    check(t["rotation"].keys() == sel.ids("rotation"), "rotation set")
    for (j, i), uid in sel.keys.items():
        ed, main, s = [t[k][uid] for k in ("edge", "main", "single")]
        check(
            int(ed["dr3_source_id"]) == uid and -0.25 <= val(ed, "magnitude_difference") <= 0.35,
            "unexpected cross-match",
        )
        check(
            val(main, "ref_epoch") == 2017.5 and separation(sel.stars[j], i, main) < 9.999,
            "position",
        )
        check(s["radial_velocity_single_is_valid"] == "true", "invalid single")
        v = velocity(s, "radial_velocity_single")
        if uid in t["orbit"]:
            orb = t["orbit"][uid]
            check(
                orb["solution_type"] == "SB1"
                and not orb["velocity_scan_angle_cosine1"]
                and not orb["velocity_scan_angle_sine1"],
                "additional orbit term",
            )
            check(
                main["radial_velocity_origin"] == "nss_two_body_orbit"
                and abs(velocity(main)[0] - val(orb, "center_of_mass_velocity")) < 1e-5,
                "gamma",
            )
        else:
            check(
                main["radial_velocity_origin"] == "all_source_rvs" and velocity(main) == v,
                "unexpected main provider",
            )
    return sel, subsets
