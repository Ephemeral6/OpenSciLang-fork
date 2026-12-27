"""附带检查：按表 8 印刷式重算表 9 各理论列（E 单位 GPa）。输入为 Europe PMC 全文转成的纯文本。"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
t=open(sys.argv[1],encoding='utf-8').read().replace('\n',' ')
i=t.index('Equation (12): E (GPa) |'); seg=t[i+len('Equation (12): E (GPa) |'):]
seg=seg[:seg.index('Figure 7')]
toks=[x.strip() for x in seg.split('|') if x.strip()]
rows=[];k=0
while k<len(toks):
    if toks[k].startswith('C'): k+=1
    rows.append([float(v) for v in toks[k:k+9]]); k+=9
j=t.index('Modulus of Elasticity/E(GPa) |'); s6=t[j+30:]; s6=s6[:s6.index('To better')]
tk=[x.strip() for x in s6.split('|') if x.strip()]
fs=[];k=0
while k<len(tk):
    if tk[k].startswith('C'): k+=1
    fs.append(float(tk[k+1])); k+=4
fm={6:("7770 f^0.33",lambda f:7.770*f**0.33),7:("370 f + 13100",lambda f:(370*f+13100)/1000),
    8:("634.43 f + 3057.6",lambda f:(634.43*f+3057.6)/1000),9:("378 f + 8242",lambda f:(378*f+8242)/1000),
    11:("1e5/(2.8+40.1/f)",lambda f:100/(2.8+40.1/f)),12:("1e5/(2.2+34.7/f)",lambda f:100/(2.2+34.7/f))}
print("行数", len(rows), len(fs))
for e,(name,fn) in fm.items():
    col=e-4
    d=[r[col]-fn(f) for r,f in zip(rows,fs)]
    rr=[r[col]/fn(f) for r,f in zip(rows,fs)]
    print("式(%d) %-18s 相差≤0.006 GPa 的行 %2d/24, 最大|差| %.3f GPa, 表值/重算 %.4f–%.4f" % (e,name,sum(abs(x)<=0.006 for x in d),max(map(abs,d)),min(rr),max(rr)))
