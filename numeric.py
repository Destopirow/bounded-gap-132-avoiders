#!/usr/bin/env python3
"""Illustrative floating-point checks, NOT part of the proof.
Python with NumPy + SciPy. The proof certificate verify.py needs neither.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from math import log,sqrt
from scipy.optimize import brentq
from scipy.linalg import solve

def cdf(m):
    # F[p,n] = Pr(n+1-first <= p) at length n, empty case if n=0.
    F=np.zeros((m,m))
    F[0,0]=1
    n=np.arange(m,dtype=float)
    F[1,1:]=(n[1:]+1)/(4*n[1:]-2)
    for d in range(1,m-1):
        j=n[d+1:]
        F[d+1,d+1:]=F[d,d+1:]*(d+1)*(j-d)/(d*(2*j-d-1))
    return F.cumsum(axis=0)

def weights(m,x):
    h=np.arange(1,m+1,dtype=float)
    terms=x*(4-6/h)
    terms[0]=x
    return terms.cumprod()

def M(F,x,side,deriv=False):
    m=len(F)
    w=weights(m,x)
    if side=='U':
        return (F*w)[:,::-1].copy()
    # k = last value, j=m-1-k, n=number of larger values before k.
    # W(x) and x W'(x) for the compressed V return kernel.
    k=np.arange(m-1,0,-1)
    tmp=F[1:,1:]*w[1:]
    base=F[:-1,-2::-1]*(x*w[:-1][::-1])
    base[:,1:]+=tmp.cumsum(axis=1)[:,:-1]*w[:-2][::-1]
    if deriv:
        base*=k+1
        base[:,1:]+=(tmp*k[::-1]).cumsum(axis=1)[:,:-1]*w[:-2][::-1]
    base[np.arange(1,m-1),np.arange(m-2)]+=x
    return base

def pf(B):
    v=np.ones(len(B))
    for _ in range(180):
        y=B@v
        a=y.sum()
        y/=a
        if np.max(np.abs(y-v))<2e-15:
            assert np.max(np.abs(B@y-a*y)) < 2e-11
            return a,y
        v=y
    raise ArithmeticError("power iteration did not settle")

def direct(m,r,terms=4000):
    # Independent original two-endpoint recurrence, scaled at r, no compression.
    from math import comb
    c=np.zeros((m+1,m))
    c[:,0]=r
    for h in range(2,m+1):
        n=h-1
        a=0
        for p in range(1,m+1):
            if p<=n:
                a+=p*comb(2*n-p-1,n-1)//n
            c[p,h-1]=a*r**h
    # infinity is encoded by m, negative index by m+1 (a zero state).
    history=np.zeros((m+1,m+2,m+2))
    history[1,:m+1,:m+1]=r
    h=np.arange(1,m+1)
    q=np.arange(m+1)[None,:]-h[:,None]
    q[q<0]=m+1
    q[:,m]=m
    p=np.arange(m+1)-1
    p[-1]=m
    p[0]=m+1
    for n in range(2,terms+1):
        a=history[(n-h[:,None])%(m+1),m-h[:,None],q]
        seq=history[(n-1)%(m+1),p,m-1]
        history[n%(m+1),:m+1,:m+1]=c@a+r*seq[:,None]
    return history[terms%(m+1),m,m]

def test(m):
    F=cdf(m)
    sep=brentq(lambda x:weights(m-1,x).sum()-1,.25,.4,xtol=2e-15)
    def root(side):
        return brentq(lambda x:pf(M(F,x,side))[0]-1, .25,sep+2*log(m)/m**2,xtol=2e-15)
    rU=root("U")
    rV=root("V")
    def H(r):
        w=weights(m,r)
        return (w.sum()-1)/w[-1]
    R=M(F,rV,'V')
    L,l=pf(R.T)
    G,g=pf(R)
    assert abs(L-1)+abs(G-1)<1e-9
    w=weights(m,rV)
    g*=(1-rV)/(w[:-1][::-1]*w.cumsum()[:-1]@g)
    b=F[1:,:]@w
    q=l@b/(l@M(F,rV,'V',deriv=True)@g)
    z=solve(np.eye(m)-M(F,rV,'U'),np.r_[0.,g])
    kap=q*rV*(z[-1]+1-g[-1])
    if m in (10,20):
        check=direct(m,rV)
        assert abs(check-kap)<1e-9,(check,kap)
    return 1/rU,1/rV,H(rU),H(rV),(1/rV-1/rU)*m*m/log(m),kap*log(m)

if __name__=='__main__':
    print('   m    lambda_U    lambda_V         H_U         H_V  scaled_gap   kappa_log')
    for m in (10,20,50,100,200,400):
        print('%4d'%m,''.join('%12.7f'%v for v in test(m)))
    print('lim.                         %12.7f%12.7f%12.7f%12.7f'%(2,1.5-5*sqrt(2)/8,1+5*sqrt(2)/4,16/(4+5*sqrt(2))))
