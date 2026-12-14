#!/usr/bin/env python3
"""Exact rational certificate for the Mayama--Akita P3 crossover.

No floats, packages, network, or external tables. Run: python3 verify.py
"""
from fractions import Fraction as F
from math import comb

def cat(n):
    return comb(2*n, n)//(n+1)

def w(h,x):
    return cat(h-1)*x**h

def S(n,x):
    return sum(w(h,x) for h in range(1,n+1))

def large():
    """Verify the constant-size numerical inequalities for the uniform proof."""
    t=F(7,25)
    assert S(49,t)>1 and (4*t-1)/(1-(4*t)**(-49))<F(1,8)
    assert 1-t+(1-2*t)/(4*t)>1
    B,L,s=F(1),F(0),F(0)
    for a in range(1,50):
        B=t*B+F(13,16)*F(a+2,2**(a+1))
        s+=w(a,F(1,4))
        L+=B*s*F(50,50-a)**2
    assert 2*t+F(13,32)<1
    assert F(52,51)**3/2<F(11,20)
    tail=F(51**2*52,2**51)/(1-F(11,20))
    print("a=1..49: scaled upper bound in units 10^-12:",L*10**12//1,"to",L*10**12//1+1)
    print("tail a>=50: upper bound in units 10^-12:",tail*10**12//1+1)
    assert L+tail<F(19,20)

def matrix_pair(m,x):
    """Integer matrices U,R with common denominator x.denominator**m."""
    num,den=x.numerator,x.denominator
    scale=den**m
    powx=[num**h*den**(m-h) for h in range(m+1)]
    C=[cat(i) for i in range(m+1)]
    # c[h][p] = number of length h-1 avoiders with h - first <= p,
    #           or the artificial empty term at h=1.
    c=[[0]*m for _ in range(m+1)]
    c[1]=[1]*m
    for h in range(2,m+1):
        n=h-1
        for p in range(1,m):
            increment=p*comb(2*n-p-1,n-1)//n if p<=n else 0
            c[h][p]=c[h][p-1]+increment
        assert c[h][-1]==C[h-1]
    U=[[c[m-j][p]*powx[m-j] for j in range(m)] for p in range(m)]
    R=[[0]*(m-1) for _ in range(m-1)]
    for p in range(m-1):
        if p:
            R[p][p-1]+=powx[1]
        for k in range(1,m):
            j=m-1-k
            # k is the last value of the prefix; n counts preceding larger values.
            R[p][j]+=c[k][p]*powx[k+1]
            for n in range(1,j+1):
                R[p][j]+=C[k-1]*c[n+1][p+1]*powx[k+1+n]
    return U,R,scale

def witness(A,scale,sign):
    """Search for a positive v with sign*(A v - scale*v)>0 componentwise.
    Rounding is only a search heuristic. Certificate inequalities are exact."""
    v=[10**12]*len(A)
    for it in range(1,101):
        y=[sum(t*r for t,r in zip(row,v)) for row in A]
        assert min(v)>0
        if min(sign*(z-scale*u) for z,u in zip(y,v))>0:
            return it
        v=[(z*10**12)//max(y) for z in y]
    raise ArithmeticError(("no certificate",len(A),sign))

def separator(m):
    if m<=7:
        return {2:F(3,4),3:F(565,1000),4:F(477,1000),5:F(429,1000),
                6:F(399,1000),7:F(378,1000)}[m]
    # Floor of 10^6 times the root of S_{m-1}=1. No approximation is
    # needed for validity: only the final exact matrix inequalities matter.
    Q=10**6
    lo,hi=Q//4,Q
    while hi-lo>1:
        mid=(lo+hi)//2
        if S(m-1,F(mid,Q))<1:
            lo=mid
        else:
            hi=mid
    return F(lo,Q)

def small():
    print("m  x  U-sign  R-sign  U-iterations  R-iterations")
    for m in range(2,50):
        x=separator(m)
        U,R,scale=matrix_pair(m,x)
        sign=1 if m<=4 else -1
        u=witness(U,scale,sign)
        v=witness(R,scale,-sign)
        print(m,x,sign,-sign,u,v)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O: assertions are part of verification.")
    large()
    small()
    print("PASS: all finite Perron certificates and large-m constants.")
