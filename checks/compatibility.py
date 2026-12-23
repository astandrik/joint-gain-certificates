"""Rational checks for Theorem 4A. The finite grids test the proof, not optimality over real endpoints."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json

ZERO,ONE=F(0),F(1)


def parameters(n,x):
    assert n>1 and F(1,n+1)<x<=F(1,n)
    eta=((n+1)*x-1)/(n+2)
    a,b=x-2*eta,x-eta
    eps=eta**3/(4*a)
    assert 0<eta<=x/(n+2)<=x/4 and a==1-n*b
    assert 0<eps<a<b<x<=1-x and b*eps>=eta**3/4
    return eta,a,b,eps


def lower_mass(n,x):
    # Independently encode the law by its atomic masses and constant densities.
    eta,a,b,eps=parameters(n,x)
    atoms=[(ZERO,x-eps),(a,eps+eta**2/2)]
    density=[(ZERO,a,ONE),(a,b,ONE-eta/2),(b,ONE-x,ONE)]
    assert all(p>0 for _,p in atoms) and all(l<r and w>0 for l,r,w in density)
    assert sum(p for _,p in atoms)+sum((r-l)*w for l,r,w in density)==ONE
    mean=sum(z*p for z,p in atoms)+sum((r*r-l*l)*w/2 for l,r,w in density)
    assert mean==(1-x)**2/2
    assert 1-2*mean==2*x-x*x
    def cdf(t,left_limit=False):
        return (sum(p for z,p in atoms if z<t or (not left_limit and z==t))
                +sum(max(ZERO,min(t,r)-l)*w for l,r,w in density))
    # Check all breaks on both sides. Between breaks the differences are affine.
    for s,side in product(sorted({ZERO,a,b,x,ONE-x,ONE}),(False,True)):
        g=cdf(s,side)
        g0=min(ONE,s+x)
        if s==0 and side:
            assert g==0
            continue
        at_start=s<a or (s==a and side)
        change=-eps if at_start else max(ZERO,(b-s)*eta/2)
        assert g==g0+change and change<=eta**2/2
        fa=ONE if s==1 and not side else max(ZERO,s-x)
        assert fa<=g<=1
    assert cdf(0)==x-eps and cdf(a)-cdf(a,True)==eps+eta**2/2
    return cdf


def packing(n,x,points):
    eta,a,b,eps=parameters(n,x)
    cdf=lower_mass(n,x)
    s=sorted(set(points)|{ZERO,a,b,x,ONE-x,ONE})
    old,new={},{}
    for i,l in enumerate(s):
        for j in range(i,len(s)):
            r=s[j]
            d=r-l
            # The other law has an atom at 1. Use Pr(A<r), including for r=1.
            less=max(ZERO,r-x)
            old[i,j]=d*max(ZERO,min(ONE,l+x)-less)
            new[i,j]=d*max(ZERO,cdf(l)-less)
            assert old[i,j]<=x*x-min((d-x)**2,x*x)
            assert new[i,j]<=old[i,j]+d*eta**2/2
            if l<a and abs(d-x)<eta:
                assert old[i,j]-new[i,j]==eps*d
            if l>=b:
                assert new[i,j]==old[i,j]
    def best(val):
        # Iterate over ending positions, taking up to n pieces, including empty layouts.
        prev=[ZERO]*len(s)
        for k in range(n):
            curr=[ZERO]
            for j in range(1,len(s)):
                curr.append(max(curr[-1],max(prev[i]+val[i,j] for i in range(j))))
            prev=curr
        return prev[-1]
    assert best(old)==n*x*x
    score=best(new)
    assert score<=n*x*x-eta**3/4
    # A second method enumerates every 2-block layout on small grids.
    if n==2:
        assert score==max(new[i,j]+new[k,l] for i,j,k,l in
                          combinations_with_replacement(range(len(s)),4))
    return score


def shift():
    # Integrate the lengths of successful shift sets in the common shift parameter.
    count=0
    for n in range(1,9):
        for d in [F(1,n+1),F(1,3*(n+1))]+([F(3,4),F(99,100)] if n==1 else []):
            q=(1-d)/n
            assert d<=q or n==1
            for i,j in combinations_with_replacement(range(13),2):
                lo,hi=F(i,12),F(j,12)
                length=sum(max(0,min(q,hi-d-k*q)-max(0,lo-k*q)) for k in range(n))
                assert length==max(0,hi-lo-d)
                count+=1
    return count


def check():
    assert __debug__
    laws,grids,wide=0,0,0
    for n in [*range(2,33),100,1000,10**6]:
        low,top=F(1,n+1),F(1,n)
        for fraction in [F(1,10**7),F(1,31),F(1,4),F(1,2),F(3,4),F(999,1000),ONE]:
            x=low+(top-low)*fraction
            lower_mass(n,x)
            laws+=1
            if n<=8:
                points={F(i,24) for i in range(25)}|{i*x for i in range(n+1)}
                answer=packing(n,x,points)
                grids+=1
                if n==2 and x==top:
                    example=answer
        for x in [top+(1-top)*p for p in (F(1,10**6),F(1,8),F(1,2),ONE)]:
            limit=n*x*x-(n*x-1)**2/n
            assert n*x>1 and limit==n*(top*(2*x-top))<n*x*x
            assert 2*x-x*x-low<=limit
            wide+=1
    return dict(cdf_and_moment_checks=laws,grid_layout_optima=grids,
                excess_length_checks=wide,integrated_shifts=shift(),
                n2_x_half_grid_reward=str(example),n2_x_half_closed_form_limit=str(F(1,2)-F(1,2048)))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(check(),sort_keys=True))
