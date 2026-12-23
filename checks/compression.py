"""Independent finite-law checks of the sharp N-segment bound.

Scalar law. Multiply positions and weights by a common grid size m.
For this grid with integer support the continuous optimum can be found
without discretization error. To see this, round all
ordered endpoints by the SAME uniform shift. For integral atoms the active
events can only expand and expected lengths are unchanged. The [0,m] cap
is automatic for disjoint intervals here. Thus a grid optimum suffices.
"""
import json
from fractions import Fraction as F
from itertools import combinations_with_replacement


def values(x,y,m,nmax):
    n=len(x)
    assert len(y)==n and 0<=min(x+y)<=max(x+y)<=m
    A=[sum(i>=k for i in x) for k in range(m+1)]
    B=[sum(i<=k for i in y) for k in range(m+1)]
    full=sum(max(0,A[t+1]+B[t]-n) for t in range(m))
    D=[0]*(m+1)
    scores=[]
    for t in range(1,nmax+1):
        prev=D
        D=[0]*(m+1)
        for b in range(1,m+1):
            D[b]=max(D[b-1],max(prev[a]+(b-a)*max(0,A[b]+B[a]-n) for a in range(b)))
        short=D[m]
        assert 0<=full-short and (t+1)*(full-short)<m*n
        scores.append(F(full-short,m*n))
    return scores


def run():
    count=0
    for m,n in ((3,3),(4,4),(5,3)):
        laws=list(combinations_with_replacement(range(m+1),n))
        for x in laws:
            for y in laws:
                values(x,y,m,4)
                count+=4
    rates=[]
    # x rounds the clamped law down and y rounds the other up.
    for N in range(1,13):
        for mult in (3,6,12,24):
            m=mult*(N+1)
            x=[min(m,i+mult) for i in range(m)]
            y=[max(0,i+1-mult) for i in range(m)]
            gap=values(x,y,m,N)[-1]
            assert 0<F(1,N+1)-gap<=F(2,m)
            rates.append([N,m,str(gap)])
    # Exact continuous examples on the mesh for the lower certificate.
    # Prefix sums are not used. An interval can start or end at an atom.
    analytic=0
    for N in range(1,31):
        m=4*(N+1)
        for rho in (F(0),F(1,3),F(9,10)):
            r=1-rho
            dp=[F(0)]*(m+1)
            W=[[r*(b-a)*max(0,min(m,a+4)-max(0,b-4))/(m*m) for a in range(b)] for b in range(m+1)]
            for _ in range(N):
                old=dp
                dp=[F(0)]*(m+1)
                for b in range(1,m+1):
                    dp[b]=max(dp[b-1],max(old[a]+v for a,v in enumerate(W[b])))
            assert dp[m]==r*N/(N+1)**2
            assert r*F(2*N+1,(N+1)**2)-dp[m]==r/(N+1)
            analytic+=1
    return dict(strict_finite=count,empirical=rates,analytic_mesh=analytic)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(run(),sort_keys=True))
