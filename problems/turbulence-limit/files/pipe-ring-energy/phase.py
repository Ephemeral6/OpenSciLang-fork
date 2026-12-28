"""Retrospective test of reusing the offset selected on a different ring or band."""
from pathlib import Path
import sys
import numpy as np

from energy import N, LENGTHS, energy, read, save


def curves(data,ring,K):
    selected = [r for r in data if int(r["ring"])==ring and int(r["mode"])<=K]
    def vec(key):
        return np.array([float(r[key]) for r in selected]).reshape(6,K)
    q = vec("q_re")+1j*vec("q_im")
    v = vec("v_re")+1j*vec("v_im")
    tau = vec("T_re")+1j*vec("T_im")
    factor = 2*vec("H")+vec("Y")+vec("J")
    return q, factor*tau/2, factor*v/vec("response")


def errors(q,b):
    # Independent real sine/cosine evaluation on all offsets.
    t = np.outer(np.arange(N), 2*np.pi*np.arange(1,q.shape[1]+1)/N)
    f = (b*q.conj()).sum(axis=0)
    return 1+(energy(b)-2*(np.cos(t) @ f.real-np.sin(t) @ f.imag))/energy(q)


def signed(k):
    return k if k<N//2 else k-N


def main(out):
    data = read(out/"modes.csv")
    ref = {(int(r["ring"]),int(r["K"])):r for r in read(out/"scores.csv") if r["variant"]=="main"}
    values = []
    for K in (4,8,16):
        for ring in (17,21):
            q, T, U = curves(data, ring, K)
            other = curves(data,38-ring,K)
            for lab,j,b in (("wall",1,T),("velocity",2,U)):
                e,ex = errors(q,b), errors(other[0],other[j])
                loc = int(np.argmin(e))
                loc2 = int(np.argmin(ex))
                if lab=="wall":
                    assert loc==int(ref[(ring,K)]["best_shift"])
                    assert max(abs(e[0]-float(ref[(ring,K)]["full"])),
                               abs(e.min()-float(ref[(ring,K)]["best_shift_error"])))<1e-11
                for train, test, name in ((slice(None),slice(None),"all"),
                                          (slice(0,3),slice(3,6),"short_to_long"),
                                          (slice(3,6),slice(0,3),"long_to_short")):
                    offset = int(np.argmin(errors(q[train],b[train])))
                    evals = errors(q[test],b[test])
                    values.append(dict(ring=ring,K=K,predictor=lab,split=name,
                                       zero=evals[0],minimum=evals.min(),at_fit=evals[offset],
                                       selected=signed(offset),other_ring=signed(loc2),
                                       at_other_ring=evals[loc2],as_good=np.sum(evals<=evals[0]+1e-12)))
                if lab=="wall":
                    print(ring,K,signed(loc),signed(loc2),e[0],e[loc],e[loc2])
    save(out/"phase.csv",values)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
