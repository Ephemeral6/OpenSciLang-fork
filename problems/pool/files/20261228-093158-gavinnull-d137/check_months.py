# Month-level and season-level identities for the same table (pp. 182-186), own transcription of "Сумма" rows.
# Imports the period rows T from check_table.py (same directory).
import sys, io, contextlib, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from decimal import Decimal as D
with contextlib.redirect_stdout(io.StringIO()):
    from check_table import T
# (listed days, listed month total, listed monthly daily mean); None where the table has no "Сумма" row (single-row March)
M = {
 ("2013","I"):  {"Mar":(30,"612.6","22.7"),"Apr":(30,"816.25","282"),"May":(31,"1047.6","33.8"),"Jun":(30,"1300.16","41.9"),"Jul":(31,"1909.5","61.6"),"Aug":(31,"1762","56.8")},
 ("2013","II"): {"Mar":(27,"612.6","22.7"),"Apr":(30,"660.64","22.0"),"May":(31,"834.48","7.6"),"Jun":(30,"379.24","12.6"),"Jul":(31,"867.01","28.0"),"Aug":(31,"1067.49","34.14")},
 ("2013","III"):{"Mar":(27,"634.6","23.5"),"Apr":(30,"663.7","22.10"),"May":(31,"260.75","8.4"),"Jun":(30,"350.2","11.7"),"Jul":(31,"271","8.7"),"Aug":(31,"180.93","5.8")},
 ("2014","I"):  {"Apr":(30,"1165.2","38.84"),"May":(31,"1514.02","48.8"),"Jun":(30,"1387.35","46.3"),"Jul":(31,"1466.74","47.3"),"Aug":(31,"1359.2","50.3")},
 ("2014","II"): {"Apr":(30,"568.4","18.9"),"May":(31,"152.29","4.9"),"Jun":(30,"538","17.9"),"Jul":(31,"887.84","28.6"),"Aug":(31,"1050","33.9")},
 ("2014","III"):{"Apr":(30,"691.82","23.1"),"May":(31,"163.14","5.3"),"Jun":(30,"250.9","8.4"),"Jul":(31,"401.74","13.0"),"Aug":(31,"142","4.6")},
 ("2015","I"):  {"Apr":(30,"692.19","23.1"),"May":(31,"1427.49","46.0"),"Jun":(30,"1709.18","57.0"),"Jul":(31,"1112.4","35.9"),"Aug":(31,"1062.6","34.3")},
 ("2015","II"): {"Apr":(30,"603.3","20.1"),"May":(31,"929.18","30"),"Jun":(30,"256","8.5"),"Jul":(30,"445.2","14.8"),"Aug":(31,"663.6","21.4")},
 ("2015","III"):{"Apr":(30,"603.3","20.1"),"May":(31,"187.17","6.0"),"Jun":(30,"320","10.7"),"Jul":(31,"285.22","9.2"),"Aug":(31,"112.7","3.6")},
}
SEASON = {("2013","I"):(183,"74448.1"),("2013","II"):(181,"3821.45"),("2013","III"):(180,"2452.2"),
          ("2014","I"):(177,"7411.4"),("2014","II"):(169,"3515.41"),("2014","III"):(169,"1968.6"),
          ("2015","I"):(None,"6291.56"),("2015","II"):(None,"3185.0"),("2015","III"):(None,"1795.6")}
bs = bd = bm = 0
for key, months in T.items():
    tot = D(0); dtot = 0
    for mon, rows in months.items():
        s = sum(D(c) for _, _, c in rows); dsum = sum(n for _, n, _ in rows)
        tot += s; dtot += dsum
        if mon not in M[key]:
            continue
        nd, ms, mm = M[key][mon]
        if abs(s - D(ms)) > D("0.05"):
            bs += 1; print("MSUM", key, mon, "sum of periods", s, "printed", ms)
        if dsum != nd:
            bd += 1; print("DAYS", key, mon, "durations", dsum, "printed", nd)
        if abs(D(ms) / nd - D(mm)) > D("0.1"):
            bm += 1; print("MEAN", key, mon, "printed total/printed days = %.2f" % (D(ms) / nd), "printed mean", mm)
    sd, st = SEASON[key]
    print("SEASON", key, "sum of period totals", tot, "printed", st, "| duration sum", dtot, "printed days", sd)
print("bad month sums", bs, "bad month days", bd, "bad month means", bm)
iii_aug = [D("5.8"), D("4.6"), D("3.6")]
print("III Aug table monthly daily means 2013-2015 mean = %.2f (text p.186 says 46,4)" % (sum(iii_aug) / 3))
print("Eq.(1) control: 100*1*1.4*(25-18.75) =", 100 * D(1) * D("1.4") * (D(25) - D("18.75")))
