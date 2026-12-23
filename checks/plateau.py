"""Independent finite checks for the equality range of the additive loss.

All calculations use rational numbers. Step functions here supply honest
continuous examples, tested on finite grids. They do not prove necessity.
"""
from fractions import Fraction as F
from math import comb,factorial
import json


def renewal_terms(t,limit):
    """Convolution powers of Uniform(0,1), including the unit at order zero."""
    assert t>=0
    for n in range(limit+1):
        a=sum((-1)**j*comb(n,j)*(t-j)**(n+1) for j in range(min(n,int(t))+1))
        # Integral of the inclusion-exclusion formula for the CDF of a uniform sum.
        yield a/factorial(n+1)


def exponential(y,n):
    term=total=F(1)
    for j in range(1,n+1):
        term*=y/j
        total+=term
    ratio=y/(n+1)
    assert 0<=ratio<1
    return total,total+term*ratio/(1-ratio)


def formula(t,n):
    """Integrate q using Q(t)=q(t)-1+Q((t-1)_+), then use exponentials."""
    lo,hi=F(0),F(0)
    for j in range(int(t)+1):
        s=t-j
        lo-=1
        hi-=1
        for k in range(int(s)+1):
            r=s-k
            a,b=exponential(r,n)
            c=(-1)**k*r**k/factorial(k)
            lo+=min(c*a,c*b)
            hi+=max(c*a,c*b)
    return lo,hi


def cutoff(n):
    L=n+1
    t=F(n-1,2)
    limit=42
    partial=sum(renewal_terms(t,limit))
    ratio=t/(limit+3)
    tail=t**(limit+2)/factorial(limit+2)/(1-ratio)
    lo,hi=formula(t,limit)
    lower,upper=max(lo,partial),min(hi,partial+tail)
    assert lower<=upper and upper-lower<F(1,10**14)
    assert t*t<=lower
    assert upper<=t*t+t
    v0=F(2*n+1,L*L)
    a,b=((2*n+1+2*r)/(L*L) for r in (lower,upper))
    assert v0<=a<=b<1
    if n==1:
        assert a==b==v0==F(3,4)
    else:
        assert a>F(3*n,L*L)>v0
        slope=1+F(1,L)/(1-a)
        assert n*slope>n+slope
    p=int(10**10*a)
    assert p==int(10**10*b)
    return {'v_start':str(v0),'floor_1e10_end':p},a,b


def check_grid(n,m,profile):
    """A pointwise piecewise-constant k. Run a separate layout dynamic program."""
    L=n+1
    last=L*m
    half=(n-1)*m//2
    assert 2*half==(n-1)*m
    values=[]
    for j in range(half):
        values.append(1+sum(values[max(0,j-m):j],F(0))/m)
    core=values+values[::-1]
    if profile=='zero':
        core=[F(0)]*len(core)
    elif profile=='asymmetric':
        core=[F(1 if j%3==0 else 0) for j in range(len(core))]
    elif profile=='constant':
        core=[F(1)]*len(core)
    else:
        assert profile=='stair'
    k=[F(0)]*m+core+[F(0)]*m
    H=[F(0)]
    for z in k:
        H.append(H[-1]+z/m)
    # On each mesh cell, sliding integrals are affine. Both endpoint tests are needed.
    for i,z in enumerate(k):
        for j in (i,i+1):
            assert 0<=z<=1+H[j]-H[max(0,j-m)]
            assert z<=1+H[min(last,j+m)]-H[j]
    # Recover the endpoint CDFs by densities, including the two extreme atoms.
    W=[1+H[i+m]-H[i] for i in range(last-m+1)]
    G=[F(1)]
    Fleft=[F(0)]*(m+1)
    for i in range(last-m):
        mean=(W[i]+W[i+1])/2
        G.append(G[-1]+(mean-k[i])/m)
        Fleft.append(Fleft[-1]+(mean-k[i+m])/m)
    assert G[-1]==L and Fleft[-1]==L-1
    G+=[F(L)]*m
    assert G==sorted(G) and Fleft==sorted(Fleft)
    assert [G[i]-Fleft[i+m] for i in range(last-m+1)]==W
    assert sum(W[::m][:-1])==n+H[-1]
    assert all(sum(W[j::m][:n])==n+H[-1] for j in range(m+1))
    # Check the full moment by exact integration of the two piecewise-quadratic CDFs.
    # Trapezoid errors for the two cancel after translation by one.
    integral=sum(G[i]-Fleft[i]+G[i+1]-Fleft[i+1] for i in range(last))/(2*m)
    assert integral==2*n+1+H[-1]
    score={}
    for j in range(1,last+1):
        for i in range(j):
            score[i,j]=F(j-i,m)*max(F(0),G[i]-Fleft[j])
            assert score[i,j]<=1+H[j]-H[i]
    old=[F(0)]*(last+1)
    for _ in range(n):
        new=[F(0)]
        for j in range(1,last+1):
            new.append(max(new[-1],max(old[i]+score[i,j] for i in range(j))))
        old=new
    assert old[-1]==n+H[-1]
    return len(score),integral/(L*L)


def main():
    rows={}
    grids=blocks=0
    for n in range(1,11):
        tab,a,b=cutoff(n)
        rows[n]=tab
        for m in (2,4,6):
            for p in ('zero','constant','stair','asymmetric'):
                count,v=check_grid(n,m,p)
                assert F(2*n+1,(n+1)**2)<=v<=b
                grids+=1
                blocks+=count
    return dict(grids=grids,block_checks=blocks,endpoints=rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(main(),sort_keys=True))
