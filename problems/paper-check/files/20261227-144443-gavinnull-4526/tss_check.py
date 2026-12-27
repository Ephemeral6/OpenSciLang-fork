from fractions import Fraction as F
tn, fp, fn, tp = 149310, 463, 2475, 147752
N = tn + fp + fn + tp
neg, pos = tn + fp, tp + fn
acc = F(tn + tp, N)
tss = F(tp, pos) - F(fp, neg)
print("N", N, "neg", neg, "pos", pos)
print("accuracy %", float(acc * 100))
print("TSS (transit positive)", float(tss))
print("TSS (no-transit positive)", float(F(tn, neg) - F(fn, pos)))
print("TSS transposed matrix", float(F(tp, tp + fp) - F(fn, tn + fn)))
print("round2", round(float(tss), 2), "TSS>=0.975", tss >= F(975, 1000))
# misreading control: TSS stays >=0.975 unless errors exceed this many
print("max errors keeping TSS>=0.975 if all in smaller row:", int(F(25, 1000) * min(neg, pos)))