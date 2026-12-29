"""Positive/negative controls with synthetic changes to development inputs."""
from pathlib import Path
import sys,unittest
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from expansion import public_bank, base, starts
from assay import test,forecast

def identity(b,o,m,s):
    return b.copy()

def adjust(b,o,m,s):
    # Rotation in the transverse plane. Old means and energies are unchanged.
    y=b.copy()
    y[:,0]=b[:,0]*np.cos(.04)-b[:,2]*np.sin(.04)
    y[:,2]=b[:,0]*np.sin(.04)+b[:,2]*np.cos(.04)
    return y

def over(b,o,m,s):
    y=b.copy()
    y[0,2]+=5.01
    return y

def fail(b,o,m,s):
    return b+np.nan

def shifted(b,o,m,s):
    y=b.copy()
    y[:,1]+=2.
    y[:,2]+=1.
    return y

def exhaust(b,o,m,s):
    for _ in range(5001):
        o(b)
    return b

class Controls(unittest.TestCase):
    def setUp(self):
        self.b=np.tile([25.,92.,1.,10.,80.,9.],(15,1))
        self.old=public_bank(0)
    def test_changes(self):
        def m(b):return b[:,2].mean()
        self.assertTrue(test(adjust,self.b,self.old,m,5.)["success"])
        for w in (identity,over,fail,shifted):
            self.assertFalse(test(w,self.b,self.old,m,5.)["success"])
        # A new peer measurement can remove a previously valid distinction.
        new=lambda b:np.r_[self.old(b),m(b)]
        self.assertFalse(test(adjust,self.b,new,m,5.)["success"])
    def test_calls(self):
        self.assertEqual(test(exhaust,self.b,lambda b:np.zeros(4),lambda b:0.,1.)["error"],"RuntimeError")
    def test_held_inputs(self):
        def bad(h,m):
            h[0,:]=0.
            return 0.,0.
        with self.assertRaises(ValueError):forecast(bad,np.ones((200,8)),lambda b:0.)
    def test_scale(self):
        x=np.loadtxt("train.csv",delimiter=",",skiprows=1)
        a=np.array([self.old(x[j:j+15,:6]) for j in starts(x,0,len(x))])
        np.testing.assert_allclose(a.mean(0),0.,atol=1.e-12)
        np.testing.assert_allclose(a.std(0),1.,atol=1.e-12)
        self.assertEqual(np.linalg.matrix_rank(a,tol=1.e-10),4)

if __name__=="__main__":unittest.main()
