"""Side checks: Table 2 duration/intensity, Zone-5 severity Sen/tau, quoted sentences and ref [42]."""
import re, html, sys
s = html.unescape(re.sub(r"<[^>]+>", " ", open(sys.argv[1], encoding="utf-8").read()))
s = re.sub(r"\s+", " ", s)
M = {m: i for i, m in enumerate("January February March April May June July August September October November December".split(), 1)}
t2 = [  # (start, end, dur, sev, inten, peak) transcribed from HTML Table 2
 ("November 1999","May 2001",19,-20.92,-1.10,-1.88),("August 1920","May 1921",11,-14.98,-1.36,-1.89),
 ("July 1940","October 1941",16,-15.91,-0.99,-1.38),("July 1920","June 1921",12,-17.55,-1.46,-1.94),
 ("January 1952","December 1952",12,-12.67,-1.06,-1.47),("December 1945","September 1946",10,-10.37,-1.04,-1.73),
 ("January 1918","October 1918",10,-10.71,-1.07,-1.62),("April 1968","May 1969",14,-15.07,-1.08,-1.42),
 ("December 1970","November 1971",12,-15.47,-1.29,-1.65),("August 1987","June 1988",11,-11.27,-1.02,-1.36),
 ("December 1999","September 2000",10,-9.75,-0.97,-1.53),("February 2004","November 2004",10,-12.27,-1.23,-1.94),
 ("April 1968","January 1970",22,-23.12,-1.05,-1.39),("September 2001","November 2002",15,-15.80,-1.05,-1.44),
 ("February 2000","March 2001",14,-14.38,-1.03,-1.38),("July 1920","June 1921",12,-13.62,-1.13,-1.39),
 ("July 1987","June 1988",12,-14.84,-1.24,-1.53)]
for st, en, d, sev, it, pk in t2:
    a, b = st.split(), en.split()
    cnt = (int(b[1]) - int(a[1])) * 12 + M[b[0]] - M[a[0]] + 1
    flag = [] if cnt == d else [f"months incl.={cnt}"]
    if abs(sev / d - it) > 0.005: flag.append(f"sev/dur={sev/d:.3f}")
    if pk > it: flag.append("peak>intensity")
    print(f"{st:>15} - {en:<15} dur={d:2d} sev/dur={sev/d:+.3f} I={it:+.2f} {'OK' if not flag else flag}")
sev_rows = {1: (-7.63e-2, -2.47e-3), 2: (1.57e-1, 5.15e-3), 3: (5.04e-2, 1.90e-3), 4: (-1.64e-1, -7.73e-3), 5: (-2.25e-2, -5.12e0)}
print("Severity Sen/tau:", {z: round(sen / tau, 4) for z, (tau, sen) in sev_rows.items()})
for pat in [r"did not capture any trend in drought duration[^.]*\.", r"a total 11 months[^.]*\.", r"dropped below[^.]*\.",
            r"Hamed, K\.H\.[^.]*\.[^.]*\.[^.]*\.[^.]*\.[^.]*\.", r"least squares regression line[^.]*\.", r"1902[^.]{0,120}\."]:
    for m in re.finditer(pat, s):
        print("QUOTE:", s[max(0, m.start() - 120):m.end()][:400]); break
    else:
        print("NOT FOUND:", pat)
