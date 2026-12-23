"""Local check of Corollary 4C at the exact extremal law for N=1,2,3.

On each half, k_* is an exponential or zero. Integrate it exactly up to
outward rational error. This does not import the renewal checker or q.
All lengths are in [0,N+1], with credit multiplied by N+1.
"""
from fractions import Fraction as F
from functools import lru_cache
import json

ZERO=F(0)
ONE=F(1)


@lru_cache(None)
def exp_pair(t):
    assert 0<=t<=1
    term=total=ONE
    for i in range(1,26):
        term*=t/i
        total+=term
    lo=total
    hi=total+term*t/(26-t)
    return lo,hi


def box(coeff,t):
    a,b=exp_pair(t)
    return (coeff*a,coeff*b) if coeff>=0 else (coeff*b,coeff*a)


def integrate(n,lo,hi,p=ONE,lin=ZERO):
    # Enclose the integral over [lo,hi] of (p+lin*z) k_*(z).
    # The two primitives are (p+lin*(z-1))e^(z-1), -(p+lin*(z+1))e^(n-z).
    c=F(n+1,2)
    terms=[(ZERO,ZERO)]
    a,b=max(lo,1),min(hi,c)
    if b>a:
        terms.extend([box(p+lin*(b-1),F(b-1)),box(-(p+lin*(a-1)),F(a-1))])
    a,b=max(lo,c),min(hi,n)
    if b>a:
        terms.extend([box(-(p+lin*(b+1)),F(n-b)),box(p+lin*(a+1),F(n-a))])
    return tuple(sum(col) for col in zip(*terms))


def check(n,m,scale):
    L=n+1
    T=m*L
    G=[]
    for i in range(T+1):
        s=F(i,m)
        g=integrate(n,s,s+1,s+1,-ONE)
        G.append(tuple(min(L,1+s+scale*y) for y in g))
    kfull,_=integrate(n,0,L)
    strict=unit=0
    reward={}
    for i in range(T):
        for j in range(i+1,T+1):
            s,t=F(i,m),F(j,m)
            d=t-s
            A,B=integrate(n,s,t)
            low=(1+scale*A)-d*max(0,G[i][1]+G[T-j][1]-L)
            high=(1+scale*B)-d*max(0,G[i][0]+G[T-j][0]-L)
            if d!=1:
                assert high>=low>0,(n,i,j,m,scale)
                strict+=1
            else:
                assert low<=0<=high and high-low<F(1,10**19)
                unit+=1
            # Upper bound on a mixture of this law and the whole interval.
            reward[i,j]=d*(max(0,G[i][1]+G[T-j][1]-L)+L)/2
    cur=[0]*(T+1)
    for _ in range(n):
        old=cur
        cur=[0]
        for j in range(1,T+1):
            cur.append(max(cur[-1],max(old[i]+reward[i,j] for i in range(j))))
    assert cur[-1]<(n+scale*kfull+L*L)/2
    return unit,strict


def main():
    pairs=[check(n,m,r) for n in (1,2,3) for m in (4,8,16,32) for r in (ZERO,F(1,3),ONE)]
    return dict(verified_mixture_grids=len(pairs),unit_blocks=sum(z[0] for z in pairs),
                strict_nonunit=sum(z[1] for z in pairs),dimensions=[1,2,3])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(main(),sort_keys=True))
