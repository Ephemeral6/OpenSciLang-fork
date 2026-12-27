import json, sys
rows = {}
for fn in sys.argv[1:]:
    txt = open(fn).read()
    for chunk in txt.replace('{"name"', '\n{"name"').splitlines():
        try:
            r = json.loads(chunk)
        except Exception:
            continue
        if "family_fixG_novol_quot" in r:
            rows[r["name"]] = r
print("name n flat_eq fam_eq 3n+7 flat_nv fam_nv(quot) 4n+6 fixG_nv(quot) planarity eq_gap fixG_gap")
for name, r in rows.items():
    print(name, r["n"], r["flat_eqvol"], r["family_eqvol"], r["three_n_plus_7"], r["flat_novol"], r["family_novol_quot"],
          r["four_n_plus_6"], r["family_fixG_novol_quot"], "%.1e" % r["family_planarity"], "%.2e/%.1e" % tuple(r["gap_eq"]),
          "%.2e/%.1e" % tuple(r["gap_fg"]), "repro %.1e" % r["reproduces"])
print(len(rows), "structures")
