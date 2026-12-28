# Part 2: numeric items reported in the record, recomputed after reading original.json, using its inputs (numpy, mpmath)
import numpy as np, mpmath as mp
mp.mp.dps = 30
h = mp.mpf("6.62607015e-34"); hbar = h/(2*mp.pi); kB = mp.mpf("1.380649e-23")
fa = mp.mpf(746)/10/(mp.mpf(986)/10**6)
print("G. fa = 74.6/9.86e-4 =", mp.nstr(fa,12), " 2pi*fa =", mp.nstr(2*mp.pi*fa,12), "rad/s")
m = mp.mpf("0.92e-12"); N = mp.mpf("1e10")
xa = mp.sqrt(N*hbar/(m*2*mp.pi*fa)); xf = mp.sqrt(N*hbar/(m*fa))
print("H. m=0.92 ng, N=1e10: x_rms(Omega)=%s nm  x_rms(f)=%s nm  ratio=%s" % (mp.nstr(xa*1e9,6), mp.nstr(xf*1e9,6), mp.nstr(xf/xa,8)))
print("I. T=300 K thermal baseline")
for f in ["10","1000",str(fa),"1e5","14e6"]:
    f = mp.mpf(f); Om = 2*mp.pi*f
    print("   f=%12s Hz  kT/(hbar Om)=%s  BE=%s  kT/(hbar f)=%s" % (mp.nstr(f,7), mp.nstr(kB*300/(hbar*Om),5), mp.nstr(1/mp.expm1(hbar*Om/(kB*300)),5), mp.nstr(kB*300/(hbar*f),5)))
print("J. integer products P=m_pg*omega*x2_pm2, N=P*1e-39/hbar")
for name, mpg, om, x2 in [("positive",920,int(mp.nint(2*mp.pi*fa)),2411200),("Hz in omega slot",920,75659,2411200),("tiny",1,1,1)]:
    P = mpg*om*x2; NN = P*mp.mpf("1e-39")/hbar
    print("   %-18s omega=%d P=%d N=%s" % (name, om, P, mp.nstr(NN,7)))
print("   positive/Hz ratio of N:", mp.nstr(mp.mpf(475381)/75659,8), " tiny N - 1/2 =", mp.nstr(mp.mpf("1e-39")/hbar-mp.mpf(1)/2,8))
print("K. 6000 teeth: intervals=5999, 5999*10 Hz=", 5999*10, " 14e6/5999=", round(14e6/5999,2), " (k+1)/k at k=200:", 201/200)
print("L. Eq.(1)-(2)-style estimator adapted from original.json test 7, on synthetic signals (not paper data)")
rng = np.random.default_rng(7); fs=2e6; L=400000; t=np.arange(L)/fs; k=200
def est(x, c=1.0):
    s=(x-x.mean())**2; cs=np.concatenate([[0.],np.cumsum(s)])
    Ni=c*(cs[k+1:]-cs[:-(k+1)])/k; Ni=Ni[:L-k]; N1=Ni.mean(); N2=(Ni**2).mean()
    return N1,(N2-N1)/N1**2
coh=1e5*np.cos(2*np.pi*1e5*t)
sp=np.fft.rfft(rng.standard_normal(L)); fr=np.fft.rfftfreq(L,1/fs); sp[np.abs(fr-1e5)>100]=0
th=np.fft.irfft(sp,L); th*=1e5/th.std()
for nm,x in [("coherent",coh),("thermal",th)]:
    N1,g=est(x); N1c,gc=est(x,1/(2*np.pi))
    print("   %-9s <N>=%.6e g2=%.6f | c=1/2pi: <N> ratio=%.9f g2=%.6f, g2 shift=%.3e, predicted (1-2pi)/<N>=%.3e" % (nm,N1,g,N1c/N1,gc,gc-g,(1-2*np.pi)/N1))
