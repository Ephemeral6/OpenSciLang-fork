# Independent check: phonon number from <x^2>, angular vs ordinary frequency (Python 3 + numpy + mpmath)
import numpy as np, mpmath as mp
mp.mp.dps = 40
hbar = mp.mpf("1.054571817e-34"); kB = mp.mpf("1.380649e-23")
m = mp.mpf("1e-11")            # kg, illustrative membrane effective mass (ratio does not depend on it)
f = mp.mpf("75.66e3")          # Hz, illustrative mechanical frequency
Om = 2*mp.pi*f                 # rad/s
print("A. Thermal-state <x^2> by Fock sum vs closed form; m*Om*<x^2>/hbar - (N+1/2)")
for N in ["0.5","1","10","1000","1e6"]:
    N = mp.mpf(N); q = N/(N+1)  # Bose-Einstein occupation p_n=(1-q) q^n
    # <x^2> = (hbar/(2 m Om)) * sum p_n (2n+1)
    s = mp.nsum(lambda n: (1-q)*q**n*(2*n+1), [0, mp.inf])
    x2 = hbar/(2*m*Om)*s
    print(f"  N={mp.nstr(N,6):>8}  m*Om*<x2>/hbar={mp.nstr(m*Om*x2/hbar,15):>20}  minus(N+1/2)={mp.nstr(m*Om*x2/hbar-(N+mp.mpf(1)/2),5)}")
print("B. Plug f (Hz number) where Om belongs, same measured <x^2>")
print("   ratio1 = (m f x2/hbar)/(m Om x2/hbar)   [formula <N>=m Om <x2>/hbar as written]")
print("   ratio2 = (m f x2/hbar - 1/2)/(m Om x2/hbar - 1/2) [with zero-point subtraction]")
for N in ["1","10","100","1e4","1e6"]:
    N = mp.mpf(N); x2 = hbar/(m*Om)*(N+mp.mpf(1)/2)
    r1 = (m*f*x2/hbar)/(m*Om*x2/hbar); r2 = (m*f*x2/hbar-mp.mpf(1)/2)/(m*Om*x2/hbar-mp.mpf(1)/2)
    print(f"  N={mp.nstr(N,6):>8}  ratio1={mp.nstr(r1,12)}  ratio2={mp.nstr(r2,12)}  ratio2*2pi={mp.nstr(r2*2*mp.pi,12)}")
print("  1/(2pi) =", mp.nstr(1/(2*mp.pi),12))
print("C. Invert for displacement at fixed <N>: x_rms(f)/x_rms(Om) = sqrt(Om/f) =", mp.nstr(mp.sqrt(Om/f),12), " sqrt(2pi)=", mp.nstr(mp.sqrt(2*mp.pi),12))
print("D. g2(0) under N -> c N (c=1/(2pi))")
rng = np.random.default_rng(1)
c = 1/(2*np.pi)
for label, mean in [("thermal",1e6),("thermal",5.0)]:
    # thermal: <N(N-1)> = 2<N>^2 ; intensity-based g2=<I^2>/<I>^2 is scale invariant exactly
    g2N = 2.0; g2scaled = 2.0 - 0*1  # moment form: <cN(cN-1)>/(c<N>)^2 = (c^2<N^2> - c<N>)/(c^2<N>^2)
    EN2 = 2*mean**2 + mean      # thermal <N^2>
    g2_true = (EN2-mean)/mean**2
    g2_c = (c**2*EN2 - c*mean)/(c*mean)**2
    print(f"  {label} <N>={mean:g}: g2 from <N(N-1)>/<N>^2 true={g2_true:.9f} after scaling={g2_c:.9f} diff={g2_c-g2_true:.3e}")
# time-trace intensity estimator, lasing-like amplitude with noise
t = np.linspace(0,1e-2,200001); A = 1+0.05*rng.standard_normal(t.size)
x = A*np.cos(2*np.pi*75.66e3*t); I = x**2
g2a = np.mean(I**2)/np.mean(I)**2; I2 = (np.sqrt(2*np.pi)*x)**2; g2b = np.mean(I2**2)/np.mean(I2)**2
print(f"  time-trace <I^2>/<I>^2: unscaled={g2a:.12f} scaled-by-2pi={g2b:.12f}")
print("E. Thermal baseline (classical limit) n=kT/(hbar*Om) vs Bose-Einstein; f in place of Om")
T = mp.mpf(300)
nBE = 1/(mp.e**(hbar*Om/(kB*T))-1); ncl = kB*T/(hbar*Om); nf = kB*T/(hbar*f)
print(f"  T=300K f=75.66kHz: n_BE={mp.nstr(nBE,10)} kT/(hbar Om)={mp.nstr(ncl,10)} rel diff={mp.nstr((nBE-ncl)/ncl,4)}; kT/(hbar f)/(kT/(hbar Om))={mp.nstr(nf/ncl,10)}")
print("F. Arithmetic: 74.6 Hz / 9.86e-4 =", mp.nstr(mp.mpf("74.6")/mp.mpf("9.86e-4"),8), "Hz;  bounds from 3-sig-fig rounding:",
      mp.nstr(mp.mpf("74.55")/mp.mpf("9.865e-4"),7), "-", mp.nstr(mp.mpf("74.65")/mp.mpf("9.855e-4"),7))
