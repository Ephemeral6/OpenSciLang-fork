"""Common pilot inputs and fixed group definitions. Numbers are one-based."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.signal import fftconvolve

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/"wide-harps-53"))
from harps import as_binary,original,write,rows
from orbit_data import AU
from thermal import summaries,probability,ll

LOW=(1,3,5,6,9,12,24,31)
VERY=(1,6,9,12,24,31)
ALL=tuple(range(1,33))
HIGH=tuple(v for v in ALL if v not in LOW)
LABELS="median lower_half upper_half q16 q84 q025 q975 prob_below_zero gamma50"


def catalog(root):
    pairs=[as_binary(i,t) for i,t in enumerate(original(root),1)]
    assert len(pairs)==len(ALL)
    return pairs


def groups():
    return {"low":LOW,"high":HIGH,"low_no24":tuple(k for k in LOW if k!=24),
            "very_low":VERY,"low_no1":tuple(k for k in LOW if k!=1),
            "low_no1_24":tuple(k for k in LOW if k not in (1,24)),
            "all":ALL,"low_with28":tuple(sorted((*LOW,28))),
            "high_no28":tuple(v for v in HIGH if v!=28)}


def curve(loglike,ids,t):
    return probability(loglike[np.asarray(ids)-1].sum(axis=0),t)


def compare(p,q,t):
    cdf=cumulative_trapezoid(p-q,t,initial=0)
    return [np.max(abs(cdf)),.5*np.trapz(abs(p-q),t)]


def contrast(p,q,t):
    # Distribution of X-Y under independent posterior marginals.
    # Grid samples get half mass at the endpoints before convolution.
    assert abs(np.trapz(p,t)-1)<1e-7 and abs(np.trapz(q,t)-1)<1e-7
    a,b=p.copy(),q.copy()
    a[[0,-1]]*=.5
    b[[0,-1]]*=.5
    c=np.maximum(0.,fftconvolve(a,b[::-1],mode="full"))
    d=(t[-1]-t[0])/(len(t)-1)*np.arange(-(len(t)-1),len(t))
    c/=np.trapz(c,d)
    return summaries(c,d)
