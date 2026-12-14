"""Independent certificate checker, using the original triangular split recursion.
Python 3.9+ standard library. All proof decisions use exact arithmetic.
"""
from fractions import Fraction as F
from itertools import accumulate
from math import comb
from pathlib import Path
import json
import sys

if not __debug__:
    sys.exit("Run this certificate checker without Python -O.")

root=Path(__file__).resolve().parent
obj=json.loads((root/'independent-certificates.json').read_text())
den=int(obj['denominator'])
assert den>0
records=obj['results']
assert [q['m'] for q in records]==list(range(2,50))

# Use classical Catalan convolution for total counts and the exact
# Catalan-triangle formula from Mayama–Akita for endpoint counts.
C=[1]
for n in range(1,50):
    C.append(sum(C[i]*C[n-1-i] for i in range(n)))
rows=[None,[1]*50]
for k in range(2,50):
    n=k-1
    t=[0]
    for d in range(1,k):
        count,rem=divmod(d*comb(2*n-d-1,n-1),n)
        assert rem==0
        t.append(count)
    r=list(accumulate(t))
    assert r[-1]==C[n]
    rows.append(r+[r[-1]]*(50-len(r)))
for rec in records:
    m=rec['m']
    x=int(rec['x'])
    assert 0<x<den
    u=[int(v) for v in rec['U']]
    g=[int(v) for v in rec['V']]
    assert len(u)==m and len(g)==m-1 and min(u+g)>0
    a=1 if m<5 else -1
    assert rec['direction']==a
    q=[den**i for i in range(m+1)]
    p=[x**i for i in range(m+1)]
    y=[sum(rows[k][i]*p[k]*q[m-k]*u[m-k] for k in range(1,m+1)) for i in range(m)]
    assert all(a*(l-q[m]*r)>0 for l,r in zip(y,u))
    assert min(a*(l-q[m]*r) for l,r in zip(y,u))==int(rec['marginU'])

    # Eliminate the split-only block using q increasing. Each z[j][i]
    # is den^(j+1) times the weighted sum of all split paths and one
    # terminal append from state (i,j), applied to vector g.
    z=[]
    for j in range(m):
        z.append([
            (p[1]*q[j]*g[i-1] if i else 0) +
            sum(rows[k][i]*p[k]*z[j-k][m-k] for k in range(1,j+1))
            for i in range(m)])
    y=z[m-1][:-1]
    assert all(-a*(l-q[m]*r)>0 for l,r in zip(y,g))
    assert min(-a*(l-q[m]*r) for l,r in zip(y,g))==int(rec['marginV'])

print('PASS: 48 independent strict Perron comparisons, m=2 through 49')

r=F(7,25); eta=F(13,16)
S=lambda j,x:sum(C[i]*x**(i+1) for i in range(j))
assert S(49,r)>1
assert F(3,25)/(1-F(25,28)**49)<F(1,8)
assert 1-2*r>4*r*r
B=F(1); bound=F(0)
for a in range(1,50):
    B=r*B+eta*F(a+2,2**(a+1))
    assert B<1
    bound+=F(2500,(50-a)**2)*S(a,F(1,4))*B
def tail(a):
    return F((a+1)**2*(a+2),2**(a+1))
assert tail(51)/tail(50)<F(11,20)
assert bound+tail(50)/F(9,20)<F(941,1000)
print('PASS: exact constants for m≥50, total loss divided by w_m < 941/1000')
