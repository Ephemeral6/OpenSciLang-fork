"""A generic constrained search written before collecting any X question.
Uses only numerical observations. It receives no labels, descriptions or meanings."""
import numpy as np

def clipped(step,peak,rms):
    v=step.reshape(15,6)
    return v/max(1.,np.max(np.abs(v))/peak,np.sqrt(np.mean(v*v))/rms)

def solve(b,observe,measure,scale,ignore=False):
    # Coordinatewise one-sided derivatives, 90 evaluations per update.
    origin=np.r_[observe(b),float(measure(b))/scale]
    def value(a):
        return np.r_[observe(a),float(measure(a))/scale]-origin
    def passed(v):
        return np.max(np.abs(v[:-1]))<=1.e-7 and abs(v[-1])>=.1
    limit=6
    for attempt in range(limit):
        goal=.15 if attempt%2==0 else -.15
        if attempt<2:
            y=b.copy()
            at=np.zeros_like(origin)
        else:
            grid=np.arange(1,91).reshape(15,6)
            y=b+(.1 if attempt<4 else 1.)*np.sin((attempt*.73+.11)*grid)
            at=value(y)
            if passed(at):return y
        for _ in range(8):
            grad=np.empty((len(at),90))
            step=1.e-4
            for j in range(90):
                probe=y.copy()
                probe.flat[j]+=step
                grad[:,j]=(value(probe)-at)/step
            need=-at.copy()
            need[-1]+=goal
            if ignore:
                grad[:-1]=0.
                need[:-1]=0.
            norm=np.maximum(np.linalg.norm(grad,axis=1),1.e-8)
            move=np.linalg.lstsq(grad/norm[:,None],need/norm,rcond=1.e-7)[0]
            candidate=b+clipped(y-b+clipped(move,2.,1.),4.98,2.98)
            if np.max(np.abs(candidate-y))<1.e-11:break
            y=candidate
            at=value(y)
            if passed(at):return y
    # Return the unchanged input if no witness was found. No ranking of near misses.
    return b.copy()

def witness(b,observe,measure,scale):
    return solve(b,observe,measure,scale,False)

def no_constraints(b,observe,measure,scale):
    # Same limits on samples and probes, but ignore old responses when choosing the step.
    return solve(b,observe,measure,scale,True)
