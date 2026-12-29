# Read each function before running. This file contains only measurement definitions.
import numpy as np
def previous(b):
    p=b[:,1].mean()
    q=b[:,4].mean()
    s=(b[:,:3]**2).sum(1).mean()
    t=(b[:,3:]**2).sum(1).mean()
    return np.array([.5*(p+q),s-t,(s+t)/(1600*np.pi),p-q,p-q,(s+t)/(1600*np.pi),
                     p-q,.5*(s+t),.5*(p+q),s-t,p,t/(800*np.pi)],dtype=float)

def extended(b):
    x,y=np.diff(b[:,1]),np.diff(b[:,4])
    a=x-x.mean()
    c=y-y.mean()
    s,t=np.linalg.norm(a),np.linalg.norm(c)
    j=0. if min(s,t)<1.e-10 else (a@(c+c[::-1]))/(2*s*t)
    r=np.diff(np.sum(b*b,axis=1))/(1600*np.pi)
    v=(a-c)@(r-r.mean())/14
    return np.array([j,v])

def instrument_X1(values):
    import numpy as np


    def measure(b):
        v = np.asarray(b, dtype=float).reshape(15, 2, 3)
        u = v / np.sqrt(np.maximum((v * v).sum(axis=2, keepdims=True), 1e-24))
        a = (u[2:] - u[1:-1] - (u[1:-1] - u[:-2])) * 1000.
        return float(.5 * np.log1p((a * a).sum(axis=2)).mean())
    return float(measure(values))

def instrument_X2(values):
    import numpy as np


    def measure(b):
        d = np.diff(b, axis=0)
        x = d - d.mean(axis=0)
        g = x.T @ x / 14.0 + 0.0001 * np.eye(6)
        return float(np.linalg.slogdet(g)[1] / 12.0)
    return float(measure(values))

def instrument_X3(values):
    import numpy as np


    def measure(b):
        v = b.reshape(15, 2, 3)
        u = v / np.maximum(np.sqrt((v * v).sum(2, keepdims=True)), 1e-12)
        d = u[1:] - u[:-1]
        x, y = (1000.0 * np.sqrt((d * d).sum(2))).T
        return float(np.log1p(2.0 * x * y / (x + y + 1e-12)).mean())
    return float(measure(values))

def instrument_X4(values):
    import numpy as np


    def measure(b):
        v = b.reshape(15, 2, 3)
        u = v / np.maximum(np.sqrt((v * v).sum(axis=2, keepdims=True)), 1.0)
        d = u[1:-1] - 0.5 * (u[:-2] + u[2:])
        a = np.sqrt((d * d).sum(axis=2))
        return float(1000.0 * np.minimum(a[:, 0], a[:, 1]).mean())
    return float(measure(values))

def instrument_X5(values):
    import numpy as np


    def measure(b):
        x = np.asarray(b, dtype=float).reshape(15, 2, 3)
        u = x / np.maximum(np.sqrt((x * x).sum(axis=2, keepdims=True)), 1e-12)
        d = np.diff(u, axis=0)
        v = np.sqrt((d * d).sum(axis=2))
        z = d[1:] + d[:-1]
        loss = v[1:] + v[:-1] - np.sqrt((z * z).sum(axis=2))
        return float(np.log1p(10000.0 * np.maximum(loss, 0.0).mean(axis=0)).mean())
    return float(measure(values))

def instrument_X6(values):
    import numpy as np


    def measure(b):
        a = np.arctan2(b[:, 0], b[:, 1]) - np.arctan2(b[:, 3], b[:, 4])
        return float(np.degrees(np.maximum.reduce(np.minimum(np.minimum(a[:-2], a[1:-1]), a[2:]))))
    return float(measure(values))

def raw(values):
    return np.concatenate((previous(values),extended(values),np.array([instrument_X1(values),instrument_X2(values),instrument_X3(values),instrument_X4(values),instrument_X5(values),instrument_X6(values)])))

_MEAN=np.array([90.10818645757585, 488.98092279563906, 3.7245006796020785, -1.5971557711529485, -1.5971557711529485, 3.7245006796020785, -1.5971557711529485, 9360.691178662457, 90.10818645757585, 488.98092279563906, 89.30960857199938, 3.6272210159263745, 0.04953815183388721, -0.009647414460503167, 1.4634667302086701, -1.5613211786366903, 1.360784869544875, 2.434924374599394, 2.782159627455054, 18.226717085607945])
_STD=np.array([19.13777265185241, 4093.6877722528334, 1.255032293927448, 22.12043892195111, 22.12043892195111, 1.255032293927448, 22.12043892195111, 3154.240187696332, 19.13777265185241, 4093.6877722528334, 22.234376387963074, 1.6131771820431868, 0.20901125559627037, 0.11373657204050443, 0.9573414190328818, 1.0062165090573483, 0.7427657597086034, 3.7422843017578544, 1.1853552073389717, 16.37125615304481])

def observe(b):
    return (raw(b)-_MEAN)/_STD
