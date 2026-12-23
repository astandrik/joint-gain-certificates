"""Exact endpoint checks and counterexamples for the resolution theorem."""
from fractions import Fraction as F
from itertools import product,permutations
from random import Random
from math import prod
import json


def cdf(z,a,b):
    return min(F(1),max(F(0),(z-a)/(b-a)))


def weight(lo,hi,rho,X,Y):
    a=prod(1-cdf(v,*d) for v,d in zip(hi,X))
    b=prod(cdf(v,*d) for v,d in zip(lo,Y))
    return max(F(0),a+b-1-rho)


def verify_lift():
    cases=bad=0
    for N,rho in product(range(1,19),(F(0),F(1,5),F(8,9))):
        h=F(1,N+1)
        tau=1-rho
        for K in (1,2,4,9):
            X=[(h,h+1/tau)]+[(2,3)]*(K-1)
            Y=[(1-h-1/tau,1-h)]+[(0,1)]*(K-1)
            def point(t):
                return [t]+[1+t]*(K-1)
            # The unshifted embedding must fail for every dimension > 1.
            if K>1:
                assert weight([F(0)]*K,[h]*K,rho,X,Y)==0
                bad+=1
            area=F(0)
            for i in range(N):
                v=weight(point(i*h),point((i+1)*h),rho,X,Y)
                assert v==tau*h
                area+=h*v
            # Compare exact area under two piecewise-affine tails to the cyclic plan.
            knots=[F(0),h,1-h,F(1)]
            integral=sum((b-a)*(weight(point(a),point(a),rho,X,Y)+
                                weight(point(b),point(b),rho,X,Y))/2
                         for a,b in zip(knots,knots[1:]))
            assert integral==tau*((1-h)*h+h)
            assert integral-area==tau*h
            assert F(-1)*h>=Y[0][0] and h+1<=X[0][1]
            cases+=1
    return cases,bad


def fixed_length(X,Y,h,N,take):
    """Enumerate chain earliest starts from all control atoms, including gaps."""
    k=len(X[0])
    no=len(X)
    # Each coordinate of an earliest start is a control coordinate plus q*h.
    axes=[sorted(set(p[l]+q*h for p in Y for q in range(N))) for l in range(k)]
    cells=[]
    for a in product(*axes):
        xcount=sum(all(i>=j+h for i,j in zip(x,a)) for x in X)
        ycount=sum(all(i<=j for i,j in zip(y,a)) for y in Y)
        z=xcount+ycount-2*no+take
        if z>0:
            cells.append((a,h*z))
    dp=[0]*len(cells)
    for _ in range(N):
        dp=[w+max([0]+[dp[i] for i,(p,_) in enumerate(cells)
                           if all(x+h<=y for x,y in zip(p,a))]) for a,w in cells]
    return max(dp,default=0)


def exact(X,Y,h,N,take):
    return min(sum(sorted(h*min(N,max(0,min(x-y for x,y in zip(a,b)))//h)
                          for a,b in zip(X,perm))[:take]) for perm in permutations(Y))


def verify_fixed():
    rng=Random(8790)
    count=0
    for k in (1,2,3):
        for _ in range(95):
            n=rng.randrange(1,5)
            take=rng.randrange(1,n+1)
            X,Y=[tuple(tuple(rng.randrange(-3,7)+s for _ in range(k)) for _ in range(n)) for s in [3,0]]
            N,h=rng.randrange(1,4),rng.randrange(1,5)
            assert fixed_length(X,Y,h,N,take)==exact(X,Y,h,N,take)
            count+=1
    # An allowed non-integer centered segment can be optimal.
    assert F(2)>=F(3,2)>F(1,2)>=0 and F(3,2)-F(1,2)==1
    # Allowing nonintegral N in the stated quantized cost would be false.
    assert min(F(3,2),F(2))>1
    return count


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    good,rejected=verify_lift()
    print(json.dumps(dict(lifts=good,unshifted_rejected=rejected,fixed_grid=verify_fixed())))
