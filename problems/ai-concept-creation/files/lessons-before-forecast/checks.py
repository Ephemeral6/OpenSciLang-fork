"""Controls using made-up paths, never a score for the scientific questions."""
import sys, itertools, unittest
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import numpy as np
from score import align, comparison, qcheck, choice
from trial import Panel, predict
from build import starts

def fake():
    a=np.arange(8640,dtype=float)
    x=np.column_stack([np.sin((i+a)/(2+i))+.0001*a for i in range(6)]+[0*a+1,0*a+1])
    x[:225,7]=0
    x[7912,6]=0
    return x

class Controls(unittest.TestCase):
    def test_mask(self):
        x=fake()
        self.assertEqual(len(starts(x,0,7200)),465)
        self.assertEqual(len(starts(x,7200,7920)),47)
        x[7200,7]=0
        self.assertEqual(starts(x,7200,7230),[7215])
        x[7229,6]=0
        self.assertEqual(starts(x,7200,7230),[])

    def test_scale(self):
        x=fake()
        f=lambda b: b[:,0].mean()
        p=Panel(x,f)
        self.assertTrue(qcheck(p,Panel(x,lambda b: -2*f(b)+7))["equivalent"])
        self.assertFalse(qcheck(p,Panel(x,lambda b: b[-1,3]))["equivalent"])
        with self.assertRaises(ValueError):
            Panel(x,lambda b: 1.)

    def test_prefix(self):
        x=fake()
        f=lambda b: b[-1,2]-b[0,3]
        p=Panel(x,f)
        for i in (7200,7215,7500,7905,7920,8355):
            z=x.copy()
            z[i-5:,:6]=-107.8*z[i-5:,:6]+1000
            q=Panel(z,f)
            np.testing.assert_array_equal(p.ordinary(i),q.ordinary(i))
            a=p.ordinary(i)
            self.assertEqual(a[0],x[i-6,2]-x[i-20,3])
            self.assertEqual(a[1],x[i-1440+14,2]-x[i-1440,3])
            self.assertNotEqual(p.get(i),q.get(i))
        v,name=choice(p)
        self.assertEqual(min(v.values()),v[name])
        with self.assertRaises(ValueError):
            predict(lambda h,m,k: (np.nan,0),x[:7195],f,0)

    def test_intervention(self):
        p=np.arange(21.)**.5
        b=p+4
        a=p-1
        y=a.copy()
        for t in (-1.,0.,.25,1.,1.5):
            out=align(a,b,y,b,b+t*(a-b),2.)
            self.assertAlmostEqual(t,out["projection"])
            self.assertEqual(out["better"]["n"],21)
        self.assertIsNone(align(a,a+.001,y,a,b,2.)["projection"])

    def test_random(self):
        self.assertEqual(comparison([1]*6,[0]*6)["prob"],1/64)
        self.assertEqual(comparison([1]*6,[1]*6)["prob"],1.)
        self.assertEqual(comparison([0]*6,[1]*6)["prob"],1.)
        g=[0,3,1,2,7,6]
        t=[0,4,1,3,5,1]
        def s(a,b):
            return sum((x-y)/(x+y) if x+y else 0 for x,y in zip(a,b))
        v=[]
        for pairs in itertools.product(*[[(x,y),(y,x)] for x,y in zip(g,t)]):
            v.append(s(*zip(*pairs)))
        self.assertEqual(sum(y>=s(g,t)-1e-12 for y in v),comparison(g,t)["tail"])

if __name__=="__main__":
    unittest.main()
