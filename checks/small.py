"""Finite controls using permutations, with no optimization libraries."""
from itertools import product, permutations, combinations_with_replacement
from random import Random
from fractions import Fraction as F
import json


def ours(x,y,cap,drop,weak=False):
    k=len(x[0])
    ranges=[range(min(i[z] for i in y)+1,max(i[z] for i in x)+1) for z in range(k)]
    p=[]
    n=len(x)
    for u in product(*ranges):
        a=sum(all(t>=v for t,v in zip(i,u)) for i in x)
        b=sum(all(t<v or (weak and t==v) for t,v in zip(i,u)) for i in y)
        val=a+b-n-drop
        if val>0:
            p.append((u,val))
    prev=[0]*len(p)
    for _ in range(cap):
        prev=[w+max([0]+[prev[i] for i,(t,_) in enumerate(p) if all(j<h for j,h in zip(t,u))]) for u,w in p]
    return max(prev,default=0)


def direct(x,y,cap,drop):
    n=len(x)
    mat=[[max(0,min(cap,min(j-k for j,k in zip(a,b)))) for b in y] for a in x]
    return min(sum(sorted(mat[i][j] for i,j in enumerate(perm))[:n-drop]) for perm in permutations(range(n)))


def exhaustive():
    count=0
    for k,n,s in [(1,3,4),(2,3,3),(3,2,2)]:
        groups=list(combinations_with_replacement(tuple(product(range(s),repeat=k)),n))
        for a,b in product(groups,repeat=2):
            for cap,drop in product(range(1,s),range(n)):
                left=ours(a,b,cap,drop)
                right=direct(a,b,cap,drop)
                if left!=right:
                    raise AssertionError((a,b,cap,drop,left,right))
                count+=1
    return count


def sampled():
    rng=Random(231223)
    ntest=0
    for k in [1,2,3,4]:
        for _ in range(160):
            n=rng.randrange(2,6)
            a,b=[tuple(tuple(rng.randrange(-2,3) for _ in range(k)) for __ in range(n)) for __ in range(2)]
            cap=rng.randrange(1,6)
            t=rng.randrange(0,n)
            data=[ours(a,b,v,0) for v in range(cap+1)]
            val=ours(a,b,cap,t)
            assert val==direct(a,b,cap,t)==max(x-t*j for j,x in enumerate(data))
            assert all(data[j+1]+data[j-1]<=2*data[j] for j in range(1,cap))
            # A lattice refinement must preserve the rescaled value.
            if k<=2 and ntest%4==0:
                scale=lambda z:tuple(tuple(2*i for i in x) for x in z)
                assert ours(scale(a),scale(b),2*cap,t)==2*val
            ntest+=1
    return ntest


def traps():
    # Strictness on tied controls.
    x=((1,),(1,))
    y=((0,),(1,))
    assert ours(x,y,1,0,True)>direct(x,y,1,0)
    # The best coupling need not be the same at successive strict thresholds.
    a,b=((1,),(2,)),((0,),(1,))
    assert direct(a,b,2,0)==2 and sum(direct(tuple((v[0]-d,) for v in a),b,1,0) for d in (0,1))==1
    # Varying the coordinates of a pair independently loses the joint law.
    a,b=((1,0),(0,1)),((0,0),(0,0))
    assert direct(a,b,1,0)==0
    assert sum(direct(tuple((i[k],) for i in a),tuple((0,) for _ in b),1,0) for k in (0,1))==2
    # A nominal 1/2 drop from each marginal costs 1/2 in the rectangle, not 1.
    assert ours(((1,),(1,)),((0,),(0,)),1,1)==1
    return 4


def cone():
    # Image T(A,B,C) = (A,B,C,A+B-C) with the positive orthant order.
    y=[(2,0,1,1),(0,2,1,1)]
    x0=[(2,2,1,3),(2,2,3,1)]
    x=[tuple(t+1 for t in v) for v in x0]
    assert all(v[0]+v[1]==v[2]+v[3] for v in x+y)
    assert min(min(i-j for i,j in zip(a,b)) for a,b in product(x,y))>=1
    lower=tuple(map(max,zip(*y)))
    upper=tuple(map(min,zip(*x)))
    # No positive length can fit both sides at once.
    assert lower[0]+lower[1]>=upper[2]+upper[3]
    assert all(i>=j+1 for i,j in zip(upper,lower))
    for q in [F(0),F(1,5),F(1,2),F(3,4)]:
        assert max(0,F(1,2)-q)<1-q
    return 4


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print(json.dumps(dict(exhaustive=exhaustive(),seeded=sampled(),traps=traps(),cone=cone()),sort_keys=True))
