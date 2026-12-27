import sys
src = open(sys.argv[1], encoding="utf-8-sig").read().split("if __name__")[0]
for z in ("5.1326", "5.14"):
    sys.argv = ["x", z]
    g = {"__name__": "pc"}
    exec(src, g)
    b = (5.11, 5.11, 0.98, 0.98, 0.985, 0.985)  # (u, r, d) with d = r + (1-r)*0.25
    print(z, g["check"](b, g["FloatOps"]), g["check"](b, g["IvOps"]))
