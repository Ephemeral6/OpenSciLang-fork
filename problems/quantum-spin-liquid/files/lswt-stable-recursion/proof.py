"""Exact operator and stability inequalities. No numerical eigenvalue estimates."""
from sympy import symbols,Matrix,diag,eye,zeros,Poly,QQ,Rational as Q,expand,cancel,diff
from pathlib import Path
from math import ceil
import sys
import csv
from forward import FAMILIES

x,n,z,s=symbols("x n z s")
START=64


def polynomials(lag):
    return [sum(p*x**i for i,p in enumerate(row)) for row in FAMILIES[lag]]


def operator(lag):
    return sum(z**j*p for j,p in enumerate(polynomials(lag)))


def theta(p):
    return expand(x*p+z*diff(p,z))


def verify_equations():
    L=operator(5)
    g=4*z*z-8*z+1
    assert not expand(g*operator(4)-3*theta(L)+(4+2*z)*L)
    assert not expand(g**2*operator(3)-3*g*theta(theta(L))+
                      3*(2*z-3)*(10*z-1)*theta(L)-(76*z*z-92*z+7)*L)


def bound(f):
    # For s=n-64 >= 0, take coefficientwise absolute ratios.
    a,b=cancel(f).as_numer_denom()
    if a==0:
        return Q(0)
    p=Poly(a.subs(n,s+START),s,domain=QQ)
    q=Poly(b.subs(n,s+START),s,domain=QQ)
    assert p.degree()<=q.degree()
    assert all(c>0 for c in q.all_coeffs()) or all(c<0 for c in q.all_coeffs())
    return max(abs(p.nth(k)/q.nth(k)) for k in range(q.degree()+1))


def inf_norm(A):
    return max(sum(bound(v) for v in A.row(i)) for i in range(A.rows))


def matrices(lag):
    ps=polynomials(lag)
    # Denominators of the recurrence cannot vanish at n>=2.
    assert all(a>=0 for a in Poly(ps[0].subs(x,n+2),n).all_coeffs())
    assert ps[0].subs(x,2)>0
    r=[cancel(-p.subs(x,n-j)/(2**j*ps[0].subs(x,n))) for j,p in enumerate(ps) if j>0]
    M=zeros(lag)
    M[0,:]=Matrix([r])
    for i in range(1,lag):
        M[i,i-1]=1
    first=zeros(lag)
    second=zeros(lag)
    for j,u in enumerate(r):
        f=cancel(u.subs(n,1/s))
        first[0,j]=f.subs(s,0)
        second[0,j]=diff(f,s).subs(s,0)
    first[1:,:]=M[1:,:]
    spectrum=[Q(1),Q(-1),Q(1,2)]+[Q(0)]*(lag-3)
    V=Matrix(lag,lag,lambda i,j:spectrum[j]**(lag-1-i))
    D=diag(*spectrum)
    assert V.inv()*first*V==D
    H=V.inv()*second*V
    J=Matrix(lag,lag,lambda i,j:H[i,j]/(spectrum[j]-spectrum[i]) if i!=j else 0)
    assert H[0,0]==Q(-3,2) and H[1,1]==Q(5,2)
    L=D+diag(*H.diagonal())/n
    for i in range(lag):
        for sign in [-1,1]:
            slack=Poly(expand(n-Q(3,2)-sign*(n*D[i,i]+H[i,i])).subs(n,s+START),s)
            assert all(v>=0 for v in slack.all_coeffs())
    print("lag",lag,"first",list(first.row(0)),"next",list(second.row(0)))
    print("V",V,"diag",list(H.diagonal()),"J",J,flush=True)
    S=V*(eye(lag)+J/n)
    inv=S.inv().applyfunc(cancel)
    assert all(c>0 for c in Poly(cancel(S.det()).as_numer_denom()[0].subs(n,s+START),s).all_coeffs()) or all(c<0 for c in Poly(cancel(S.det()).as_numer_denom()[0].subs(n,s+START),s).all_coeffs())
    prev=S.subs(n,n-1)
    mats=[]
    for k in range(3):
        A=inv*M.diff(n,k)*prev
        if k==0:
            A=A-L
        mats.append((n*n*A).applyfunc(cancel))
    K=inf_norm(mats[0].row_join(2*mats[1]).row_join(mats[2]))
    r_bound=inf_norm(inv[:,0])
    seed=inf_norm(inv.subs(n,START))
    recover=inf_norm(S.row(0))
    print("K, injection, seed, output",K,r_bound,seed,recover)
    return dict(lag=lag,K=ceil(K),entry=ceil(r_bound),seed=ceil(seed),output=ceil(recover))

def main(out):
    verify_equations()
    data=[matrices(lag) for lag in [3,4]]
    print(data)
    out.mkdir(exist_ok=True,parents=True)
    with (out/"constants.csv").open("w",encoding="ascii",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(data)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(Path(sys.argv[1]))
