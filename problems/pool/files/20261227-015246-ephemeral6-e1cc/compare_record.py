"""Compare our PDF-extracted Table 3 (t3.json) with the data list printed in recheck-fin-tube-nusselt."""
import json, re, sys, ast
rows = json.load(open(sys.argv[1]))
txt = open(sys.argv[2], encoding='utf-8').read()
blk = txt[txt.index('data=['):]
blk = blk[5:blk.index(']\nout')+1]
data = ast.literal_eval(blk)
rec = [(h, n, d, u) for h, n, D, U in data for d, u in zip(D, U)]
diff = [(i+1, r[:2]+[r[3], r[7]], rr) for i, (r, rr) in enumerate(zip(rows, rec))
        if (r[0], r[1], r[3], r[7]) != rr]
print(len(rec), "rows in record; differing:", diff)
