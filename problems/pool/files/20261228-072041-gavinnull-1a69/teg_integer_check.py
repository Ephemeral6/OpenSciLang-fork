# Independent check of the record's integer-numerator encoding (own implementation, exact rationals)
import sympy as sp
from fractions import Fraction as F
al,R,RL,K,Th,Tc = sp.symbols('alpha R R_L K T_h T_c', positive=True)
D=Th-Tc; d=R+RL; a=al*D; s=2*d**2; I=a/d
Qh = al*I*Th + K*D - R*I**2/2; Qc = al*I*Tc + K*D + R*I**2/2; P = al*I*D - R*I**2
qh = al*a*((Th+Tc)*R+2*Th*RL) + s*K*D      # record's numerator formulas, transcribed to test
qc = 2*al*a*Tc*d + s*K*D + R*a**2
p  = 2*a**2*RL
print("s*Qh-qh:",sp.simplify(s*Qh-qh)," s*Qc-qc:",sp.simplify(s*Qc-qc)," s*P-p:",sp.simplify(s*P-p))
print("qh-qc-p:",sp.expand(qh-qc-p))
print("Th*qc-(Tc*qh+s*K*D^2+R*a^2*(Th+Tc)):",sp.expand(Th*qc-(Tc*qh+s*K*D**2+R*a**2*(Th+Tc))))
# => Th*P = D*Qh - (s K D^2 + R a^2 (Th+Tc))/s  -> P/Qh < D/Th strictly when R>0 (even K=0)
# Bounds over integer domain 0<Tc<Th<=1000, 1<=alpha,R,RL<=1000, 0<=K<=1000 (milli-SI).
# All numerators are polynomials with nonnegative coefficients in alpha,R,RL,K -> max at 1000; scan Th,Tc exhaustively.
mx={'qh':0,'qc':0,'p':0,'s':0}
A=Rv=RLv=Kv=1000
for th in range(2,1001):
    for tc in range(1,th):
        dl=th-tc; dd=Rv+RLv; aa=A*dl; ss=2*dd*dd
        v={'qh':A*aa*((th+tc)*Rv+2*th*RLv)+ss*Kv*dl,'qc':2*A*aa*tc*dd+ss*Kv*dl+Rv*aa*aa,'p':2*aa*aa*RLv,'s':ss}
        for k in v: mx[k]=max(mx[k],v[k])
print("max numerators:",{k:f"{v:.4e}" for k,v in mx.items()}," <6e15:",all(v<6e15 for v in mx.values())," <2^64:",all(v<2**64 for v in mx.values()))
# Exact examples in milli-SI (mV/K, mOhm, mW/K, K): I = a/d [A], powers in mW
def ev(th,tc,alv,r,rl,k):
    dl=th-tc; dd=r+rl; aa=alv*dl; ss=2*dd*dd; i=F(aa,dd)
    return i, al_(alv,i,th,k,dl,r,'h'), al_(alv,i,tc,k,dl,r,'c'), F(alv)*i*dl - r*i*i/1000
def al_(alv,i,T,k,dl,r,side):
    # mV/K * A * K = mW; K[mW/K]*K = mW; R[mOhm]*A^2 = mW
    j = F(r)*i*i/2
    return F(alv)*i*T + k*dl + (-j if side=='h' else j)
for case in [(400,300,10,1000,1000,10),(400,300,10,1000,500,10)]:
    i,qh_,qc_,_ = ev(*case)
    p_ = qh_-qc_
    print(case,"I=",i,"A Qh=",qh_,"Qc=",qc_,"P=",p_,"mW  I^2 RL=",i*i*case[4],"eta=",p_/qh_)
i,qh_,qc_,_=ev(1000,1,1000,1000,1000,0); print("extreme K=0 case P=",qh_-qc_,">0:",qh_-qc_>0, " P/Qh < Carnot:", (qh_-qc_)/qh_ < F(999,1000))
