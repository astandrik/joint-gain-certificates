"""Test the exact value on one adversarial pair for all lists on small grids."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as tuples
import json


def prescriptions(n,h,cap):
    assert (n+1)*h<=cap
    # Count probabilities in ticks on the uniform example for unit retained mass.
    # Test tails at integer thresholds, with the endpoint atoms obtained by clipping.
    # A midpoint in each cell integrates every tail at integer cuts exactly.
    midpoints=[F(2*j+1,2) for j in range(cap)]
    A=[min(u+h,cap) for u in midpoints]
    B=[max(0,u-h) for u in midpoints]
    test=[sum(y>=j for y in A) for j in range(cap+1)]
    ctrl=[sum(y<=i for y in B) for i in range(cap+1)]
    def score(i,d):
        return d*max(0,test[i+d]+ctrl[i]-cap)
    assert test==[min(cap,cap+h-i) for i in range(cap+1)]
    assert ctrl==[min(cap,h+i) for i in range(cap+1)]
    @lru_cache(None)
    def best(lst,end):
        if not lst or end<=0:
            return 0
        ans=best(lst,end-1)
        for k,d in enumerate(lst):
            if d<=end:
                ans=max(ans,score(end-d,d)+best(lst[:k]+lst[k+1:],end-d))
        return ans
    def lists(prefix=(),limit=1):
        # Nondecreasing tuples represent all multisets.
        yield prefix
        if len(prefix)<n:
            for d in range(limit,cap-sum(prefix)+1):
                yield from lists(prefix+(d,),d)
    checked=0
    for lst in lists():
        goal=sum(d*max(0,2*h-d) for d in lst)
        assert goal==best(lst,cap)
        keep=[z for z in lst if z<2*h]
        if len(keep)>=2:
            keep=[keep[-1],*keep[:-2],keep[-2]]
        reward=0
        s=max(0,h-keep[0]) if keep else 0
        for d in keep:
            assert s<=cap-h and s+d>=h and s+d<=cap
            reward+=score(s,d)
            s+=d
        assert goal==reward
        checked+=1
    return checked


def rectangle():
    # Corner atom, two line components, then the unrestricted area integral.
    # Restricting to A-B>x can only decrease this sum.
    n=0
    for i,j in tuples(range(51),2):
        if i==j:
            continue
        s,t=F(i,50),F(j,50)
        vertical=1/(1-s)-1
        horizontal=1/t-1
        area=(1/(t-s)-1/(1-s))-(1/t-1)
        assert min(vertical,horizontal,area)>=0
        assert (t-s)*(1+vertical+horizontal+area)==1
        if i==0 or j==50:
            assert area==0
        n+=1
    return n


def fixed_length():
    # Comonotone inclusion for the two endpoint laws of the proposed mixture.
    cases,positions=0,0
    for n in range(1,10):
        widths=[F(1,n+1),F(2,2*n+3)]+([F(3,4),F(99,100)] if n==1 else [])
        for d in widths:
            for v in [F(0),d/3,d,(1+d)/2,F(1)]:
                short=min(d,v)
                alpha=(v-short)/(1-short)
                assert 0<=alpha<=1 and alpha+(1-alpha)*short==v
                # Q has an atom at zero, P has an atom at one. The other
                # portions are uniform translations through distance short.
                for i in range(20):
                    s=(1-d)*i/19
                    t=s+d
                    left=alpha+(1-alpha)*s/(1-short)
                    below=(1-alpha)*(t-short)/(1-short)
                    expected=n*d*max(0,v-d)/(1-d)
                    assert n*d*max(0,left-below)==expected
                    assert (n-1)*d<=1-d
                    positions+=1
                cases+=1
    return cases,positions


def order_matters():
    # Ticks of size 1/20. Both middle blocks need 14 ticks together.
    # The first end must be >=4 and the last start <=16 at equality.
    h,cap=4,20
    def value(order):
        @lru_cache(None)
        def dp(k,t):
            if k==0 or t==0:
                return 0
            d=order[k-1]
            best=max(dp(k-1,t),dp(k,t-1))
            if d<=t:
                w=max(0,cap-max(0,t-h)-max(0,cap-h-t+d))
                best=max(best,dp(k-1,t-d)+d*w)
            return best
        return dp(len(order),cap)
    blocked=value((1,7,7,1))
    sorted_best=value((7,1,1,7))
    assert blocked<sorted_best==28
    return [str(F(k,cap**2)) for k in (blocked,sorted_best)]



def main():
    cases=[(n,h,(n+1)*h+k) for n in range(1,7) for h in (1,2,3) for k in (0,1,4)]
    counts=[prescriptions(*c) for c in cases]
    return dict(grids=len(counts),sum_lists=sum(counts),rectangles=rectangle(),
                equal_width=fixed_length(),ordered_grid_vs_reordered=order_matters())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(main(),sort_keys=True))
