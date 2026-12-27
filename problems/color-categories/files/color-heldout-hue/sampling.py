"""Stability of top-3 selection when actual subsamples replace expected distances.
Only resample donors. Integrate the independent target draws exactly.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, sqrt
from pathlib import Path
from statistics import mean

import numpy as np

from distances import BINS, DEMO, TRAIN, FAMILY, load, ring
from predict import average, peaks, save


def sample_bins(table, size, rng, k=5):
    drawn = np.empty((size,36,k), dtype=np.int32)
    # Floyd's uniform k-subset algorithm on response indices, applied by bin.
    # Counts expand to consecutive positions of a term, in input term order.
    for b, d in enumerate(table):
        cum = np.cumsum(list(d.values()))
        n = int(cum[-1])
        for t in range(k):
            j = n-k+t
            trial = rng.integers(j+1, size=size, dtype=np.int32)
            if t:
                trial[(drawn[:,b,:t]==trial[:,None]).any(axis=1)] = j
            drawn[:,b,t] = trial
        drawn[:,b,:] = np.searchsorted(cum, drawn[:,b,:], side="right")
    return drawn


def distance_numerators(x):
    k = x.shape[-1]
    y = np.roll(x, -1, axis=1)
    # Each occurrence in x matches if its within-word rank is <= the count in y.
    overlap = np.zeros(x.shape[:2], dtype=np.int16)
    for t in range(k):
        w = x[:,:,t,None]
        overlap += (x[:,:,:t+1]==w).sum(axis=2) <= (y==w).sum(axis=2)
    return k-overlap


def top(score, wanted):
    threshold = np.partition(score, -3, axis=1)[:,-3,None]
    sure = score>threshold
    tied = score==threshold
    left = 3-sure.sum(axis=1)
    total = tied.sum(axis=1)
    weight = sure + tied*(left/total)[:,None]
    # Conditional probability of the exact three when sampling uniformly among cutoff ties.
    possible = ((score[:,wanted]>=threshold).all(axis=1)
                & (sure[:,wanted].sum(axis=1)==sure.sum(axis=1)))
    exact = np.array([1/comb(int(a),int(b)) if c else 0
                      for a, b, c in zip(total, left, possible)])
    assert np.allclose(weight.sum(axis=1), 3, rtol=0, atol=1e-12)
    return weight, exact


def controls():
    for n in range(2,9):
        for k in range(1, min(n,5)+1):
            outcomes = Counter()
            for seq in product(*(range(j+1) for j in range(n-k,n))):
                taken = set()
                for j, u in zip(range(n-k,n),seq):
                    taken.add(j if u in taken else u)
                outcomes[tuple(sorted(taken))] += 1
            assert len(outcomes)==comb(n,k) and len(set(outcomes.values()))==1
    x = np.array([[[1,1,2,3,3],[1,1,1,3,4],[1,1,2,3,3]]])
    assert distance_numerators(x).tolist() == [[2,2,0]]
    scores = np.array([[4,4,4,0,0],[6,4,4,4,4],[4,2,2,7,3],[4,4,4,4,4]])
    wt, exact = top(scores,[0,1,2])
    assert np.allclose(exact,[1,1/6,0,1/10])
    assert np.allclose(wt[1],[1,.5,.5,.5,.5])


def run(data, seed, n):
    eligible = [k for k,v in data.items() if min(map(lambda d:sum(d.values()),v))>=5]
    targets = sorted(t for t in eligible if t not in DEMO)
    series = {k:ring(data[k],5) for k in eligible}
    pred = average(series,TRAIN)
    wanted = sorted(peaks(pred))
    assert len(wanted)==3
    grouped = {g:average(series,[k for k in targets if FAMILY[k]==g])
               for g in sorted({FAMILY[t] for t in targets})}
    target = average(grouped,list(grouped))
    delta = np.array([float(x-mean(target)) for x in target])
    rng = np.random.Generator(np.random.PCG64(seed))
    draws, exact = [], []
    for j in range(0,n,500):
        size = min(n-j,500)
        score = sum(distance_numerators(sample_bins(data[k],size,rng)) for k in TRAIN)
        a, b = top(score,wanted)
        draws.append(a)
        exact.append(b)
    w = np.vstack(draws)
    v = (w*delta).sum(axis=1)/3
    hits = w[:,wanted].sum(axis=1)
    p = np.concatenate(exact)
    print(seed,n,"mean lift, MCSE, positive, mean overlap, exact, MCSE",
          v.mean(),v.std(ddof=1)/sqrt(n),(v>0).mean(),hits.mean(),p.mean(),p.std(ddof=1)/sqrt(n))
    print("top",sorted(enumerate(w.mean(axis=0)),key=lambda t:-t[1])[:7])
    return [[seed,n,j,f"{w[:,j].mean():.10f}", f"{(w[:,j].std(ddof=1)/sqrt(n)):.10f}",
             f"{delta[j]:.10f}"] for j in BINS]


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("table",type=Path)
    p.add_argument("out",type=Path)
    a = p.parse_args()
    controls()
    data, _ = load(a.table)
    results = [row for seed in [812,2026] for row in run(data,seed,50000)]
    save(a.out,"sampling.csv",["seed","replications","edge","inclusion","mcse","target_lift"],results)
