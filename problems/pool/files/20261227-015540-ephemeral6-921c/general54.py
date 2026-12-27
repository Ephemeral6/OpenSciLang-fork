"""Eq. (54)/(55) for general m, typed from the PDF, compared with Eqs. (63),(65);
and Eq. (50) vs (51) at i=j=0 against the exact integral A_00 = Gamma(n-m+q+1)."""
import mpmath as mp
import tsallis_check as t
mp.mp.dps=30
G=mp.gamma; F=mp.factorial
def F32(a1,a2,a3,b1,b2):
    return mp.hyp3f2(a1,a2,a3,b1,b2,1)
def EgL_39(m,n,q):
    return m*G(n+q)/F(n-1)*F32(1-m,-q,1-q,1-n-q,2)
def Lij(m,n,q,i,j):   # Eq. (55)
    return F32(-i,-j,n-m+q+1,q-i+1,q-j+1)/(G(q-i+1)*G(q-j+1)*mp.sqrt(F(i)*F(j)*F(n-m+i)*F(n-m+j)))
def EgL2_54(m,n,q):
    s=sum(Lij(m,n,q,i,i)**2 for i in range(m))+2*sum(Lij(m,n,q,i,j)**2 for j in range(1,m) for i in range(j))
    return (m**2*G(n+q)**2/F(n-1)**2*F32(1-m,-q,1-q,1-n-q,2)**2
            + m*G(n+2*q)/F(n-1)*F32(1-m,-2*q,1-2*q,1-n-2*q,2)
            - G(q+1)**4*G(n-m+q+1)**2*s)
for m,n,q in [(2,2,'0.5'),(2,3,'-0.75'),(2,2,'-0.75'),(3,3,'-0.3'),(3,3,'-0.75'),(3,4,'-0.75'),(3,5,'1.3')]:
    q=mp.mpf(q)
    a=EgL2_54(m,n,q)
    b=t.EgL2_m2(n,q) if m==2 else t.EgL2_m3(n,q)
    a1=EgL_39(m,n,q); b1=t.EgL_m2(n,q) if m==2 else t.EgL_m3(n,q)
    print(f"m={m} n={n} q={mp.nstr(q,4)}: EgL (39)={mp.nstr(a1,12)} vs (62/64)={mp.nstr(b1,12)} | EgL2 (54)={mp.nstr(a,12)} vs (63/65)={mp.nstr(b,12)}")
for m,n in [(2,3),(3,4)]:
    q=mp.mpf(-0.75); mn=m*n
    L1=t.EgL_m2(n,q) if m==2 else t.EgL_m3(n,q); L2=t.EgL2_m2(n,q) if m==2 else t.EgL2_m3(n,q)
    ET=(1-G(mn)/G(mn+q)*L1)/(q-1); ET2=(1-2*G(mn)/G(mn+q)*L1+G(mn)/G(mn+2*q)*L2)/(q-1)**2
    print(f"(m,n)=({m},{n}) q=-3/4 convergent: E_g[L^2]={mp.nstr(L2,12)} V_f={mp.nstr(ET2-ET**2,12)}")
q=mp.mpf(2); n=m=2
i=j=0
A50=G(q+1)**2*G(n-m+q+1)/(G(q+1)*G(q+1))
A51=G(n-m+q+1)/(G(q+1)*G(q+1))
print("A_00 exact Gamma(n-m+q+1) =",G(n-m+q+1)," Eq.(50) =",A50," Eq.(51) =",A51)
