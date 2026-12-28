from fractions import Fraction as F
import itertools
D2=F(1,4); e=F(5,1000)
for op,q11,n11,n in [("OP18-2","-192.84","-36.42","-599.89"),("OP18-3","-322.74","-36.26","-599.89")]:
    q11,n11,n=map(F,(q11,n11,n))
    Hs=[];Qs=[]
    for a,b,c in itertools.product((-e,e),repeat=3):
        s=(n+a)*D2/(n11+b); Hs.append(s*s); Qs.append((q11+c)*D2*D2*s)
    print(op,"H env [%.5f, %.5f]"%(min(Hs),max(Hs)),"Q env [%.4f, %.4f]"%(min(Qs),max(Qs)))
# sign check: opposite sign n11 would give same H after squaring (spurious)
print("opposite-sign H:", float((F("-599.89")*D2/F("36.42"))**2))
