"""Descriptive stability of the archived one-dimensional sequences.

Do not infer chain IDs from flat arrays. The block resampling estimates are
sensitivity diagnostics and do not remove sampler bias.
"""
from pathlib import Path
from hashlib import sha256
import sys

import numpy as np

from published import ARCHIVE,MAPPING,save


def block_summary(draw,size,rng,reps=2000):
    blocks=draw.reshape(-1,size)
    med=np.median(blocks,axis=1)
    boot=np.empty(reps)
    for k in range(0,reps,25):
        take=rng.integers(0,len(blocks),size=(25,len(blocks)))
        boot[k:k+25]=np.median(blocks[take].reshape(25,-1),axis=1)
    return [*np.percentile(med,[0,100]),boot.std(ddof=1),*np.percentile(boot,[2.5,97.5])]


def main(file,out):
    assert sha256(file.read_bytes()).hexdigest()==ARCHIVE
    rng=np.random.Generator(np.random.PCG64(13601))
    rows=[]
    with np.load(file,allow_pickle=False) as d:
        for key in MAPPING:
            y=d[key]
            assert y.shape==(12000,)
            ac=np.corrcoef(y[1:],y[:-1])[0,1]
            summary=np.percentile(y,[16,50,84])
            for size in [1,100,300,600,1000,3000]:
                vals=block_summary(y,size,rng)
                rows.append([key,size,len(y)//size,ac,*summary,*vals])
                if size in (1,300,3000):
                    print(key,size,*np.round([ac,*vals],6))
    save(out,"blocks","array length n_blocks lag1 q16 median q84 min_block_median max_block_median "
         "bootstrap_sd bootstrap025 bootstrap975",rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
