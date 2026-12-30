"""Constant-memory recurrences for coefficients divided by 2**n.
Ordinary Python floats suffice; a rational unit is accepted for independent tests.
"""
from math import comb

# Ascending coefficients of the Euler polynomials. The first family
# is the original equation. It is here as a negative control only.
FAMILIES={
    5:((0,0,0,-1,1),(0,-2,-7,12,-9),(0,-6,2,2,8),
       (0,8,40,64,32),(0,-104,-232,-168,-48),(0,32,80,64,16)),
    4:((0,0,0,4,-7,3),(0,2,1,1,-13,-3),(0,8,8,-22,-36,-12),
       (0,108,280,256,100,12),(0,-16,-40,-32,-8)),
    3:((0,0,0,-7,16,-12,3),(0,-2,-1,7,2,-9,-3),
       (0,2,12,2,-40,-42,-12),(0,152,500,628,376,108,12))
}


def scaled_rows(lag):
    # Horner order for t^d P_j(1/t-j).
    d=len(FAMILIES[lag][0])-1
    return [tuple(sum(p*comb(m,k)*(-j)**(m-k) for m,p in enumerate(row) if m>=k)
                  for k in range(d+1)) for j,row in enumerate(FAMILIES[lag])]


def jet(row,t):
    value=first=second=0
    for a in row:
        second=second*t+2*first
        first=first*t+value
        value=value*t+a
    return value,first,second


def weights(rows,n,one):
    t=one/n
    d,dp,dpp=jet(rows[0],t)
    for j in range(1,min(n,len(rows)-1)+1):
        a,b,c=jet(rows[j],t)
        h=-one/(1<<j)
        f=h*a/d
        fp=(h*b-dp*f)/d
        fpp=(h*c-dpp*f-2*dp*fp)/d
        yield j,f,-t*t*fp,t*t*t*(2*fp+t*fpp)


def coefficients(stop,lag=3,one=1.0,impulse=False):
    """Yield (A_n,B_n,C_n,D_n)/2**n, starting at n=0.
    In impulse mode start with zero data, adding 1 to unscaled C_2.
    """
    if lag not in FAMILIES or stop<0:
        raise ValueError("invalid lag or last order")
    rows=scaled_rows(lag)
    z=one*0
    past=[(z,z,z,z)]*2 if impulse else [(one/2,z,z,-one/4),(one/2,-one/2,-one/2,one/8)]
    yield past[0]
    if stop==0:
        return
    yield past[1]
    for n in range(2,stop+1):
        a=b=c=z
        for j,f,g,h in weights(rows,n,one):
            x,y,u,_=past[-j]
            a+=f*x
            b+=f*y-2*g*x
            c+=f*u-g*y+h*x
        if impulse and n==2:
            c=one/4
        past.append((a,b,c,a/4))
        if len(past)>lag:
            past.pop(0)
        yield past[-1]
