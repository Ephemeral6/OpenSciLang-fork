"""Negative controls for verify3.py certificates: Arb value of F(k) = 1 + lam G(k) at chosen k.
usage: python negctl3.py verify3.py cert.json lam k [k ...] [--notails]
  e.g. lam = 1000001/1000000 at the tightest frequency found by make_cert3.py must give F < 0;
  --notails drops all tail terms (the remaining measure must then fail somewhere).
"""
import sys
from fractions import Fraction as Fr
argv = sys.argv[1:]; notails = '--notails' in argv; argv = [a for a in argv if a != '--notails']
vpath, cert, lam = argv[0], argv[1], argv[2]; ks = argv[3:]
sys.argv = ['verify3.py', cert, '--lam', lam]
src = open(vpath, encoding='utf8').read().split("if __name__ == '__main__':")[0]
g = {'__name__': 'verify3'}
exec(src, g)
if notails: g['TL'].clear()
for k in ks:
    G, dG = g['GdG'](g['A'](Fr(k)))
    F = 1 + g['LAM']*G
    print(f'lam = {lam}{" (tails removed)" if notails else ""}: F({k}) = {F.str(12)}  ->  {"NEGATIVE" if F < 0 else ("positive" if F > 0 else "undecided")}')
