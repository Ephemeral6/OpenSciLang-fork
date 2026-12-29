"""Re-express WCS responses and donor inputs as alternating perimeters."""
from dataclasses import dataclass
from pathlib import Path
import sys
import numpy as np
from rings import operator

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-unseen-wcs"))
from inputs import (prepare,AREAS,sources,save,averaged,balanced,risk)
from losses import maps,pair_predictions,gram,score


@dataclass
class Response:
    n:int
    B:np.ndarray


class Board:
    def __init__(self,h=3,w=3,inside=False):
        self.h,self.w=h,w
        row=np.arange(9-h)
        if inside:
            row=row[1:-1]
        self.rows=row
        self.row=np.repeat(row,40)
        self.col=np.tile(np.arange(40),len(row))
        self.W=operator(h,w)[40*self.row+self.col]
        self.size=len(self.col)
        self.chips=np.column_stack([40*(self.row+i)+(self.col+j)%40
                                  for i in range(h) for j in range(w)])
        self.base=(h,w)==(3,3)
        assert self.chips.max()<320

    def blocks(self,start=0,width=4):
        group=((self.col-start)%40)//width
        result=[]
        for j in range(40//width):
            te=np.flatnonzero(group==j)
            used=np.unique(self.chips[te])
            tr=np.flatnonzero(~np.any(np.isin(self.chips,used),axis=1))
            n=len(self.rows)
            assert len(te)==n*width and len(tr)==n*(40-width-2*(self.w-1))
            assert set(self.chips[tr].ravel()).isdisjoint(used)
            result.append((tr,te))
        return result

    def inputs(self,V,src):
        F,J,C=src
        if self.base:
            # Mean endpoint terms, abs lightness difference and orientation
            # either cancel or are row effects on this chart.
            assert abs(self.W@V[:,[2,3,4,6,7,8]]).max()<1.e-11
            assert abs(self.W@F[:,::2]).max()<1.e-12
        visual=self.W@V[:,[0,1,5]]
        # Row indicators absorb band means for shorter control perimeters.
        if not self.base:
            visual=np.column_stack((visual,
                                  np.column_stack([self.row==r for r in self.rows[1:]])))
        p=self.W@J
        np.testing.assert_allclose(p,-self.W@C,rtol=0,atol=1.e-14)
        return visual,self.W@F[:,1::2],p

    def design(self,data,shift=0,move_all=False):
        visual,f,p=data
        def move(x):
            return np.roll(x.reshape((-1,40)+x.shape[1:]),shift,axis=1).reshape(x.shape)
        base=np.column_stack((visual,move(f) if move_all else f))
        return base,np.column_stack((base,move(p)))

    def items(self,p):
        return Response(p.n,self.W @ p.B)

    def moments(self,group):
        mat=np.zeros((3,self.size,self.size))
        for p in group:
            mat+=gram(self.items(p))
        return mat/len(group)


def donor_groups(people,areas=AREAS):
    return {g:[p for p in people if p.area==g] for g in areas}


def evaluate(board,data,mat,splits,shift=0,all_features=False):
    f,p=board.design(data,shift,all_features)
    a=score(maps(f,splits),mat)
    b=score(maps(p,splits),mat)
    return a,b
