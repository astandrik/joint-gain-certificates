"""Tests for the value-dependent bound. Integer arithmetic except for display."""
from fractions import Fraction as F
from itertools import combinations_with_replacement as comb,product
from math import isqrt
from pathlib import Path
import json,csv,sys


def check_pair(v,c,N):
    """For 0<=v<=v*, c>=N*(1-sqrt(1-v))^2 by squaring."""
    assert 0<=c<=v<=1
    assert v-c<=F(1,N+1)
    if N==1 or 1-v>=F(N*N,(N+1)**2):
        k=2-v-c/N
        assert k<=0 or k*k<=4*(1-v)


def discrete(x,y,H,N):
    """All endpoints on [0,H] are covered, no support reduction."""
    n,p=len(x),len(y)
    pos=lambda a,b:max(0,p*sum(t>=b for t in x)+n*sum(t<=a for t in y)-n*p)
    weights={(a,b):(b-a)*pos(a,b) for a in range(H+1) for b in range(a,H+1)}
    total=sum(weights[t,t+1] for t in range(H))
    previous=[0]*(H+1)
    for _ in range(N):
        old=previous[:]
        for end in range(1,H+1):
            previous[end]=max(previous[end-1],max(old[st]+weights[st,end] for st in range(end)))
    return F(total,n*p*H),F(previous[-1],n*p*H)


def counterexample():
    y=(0,0,0,1,2,3,4,5)
    x=tuple(15-i for i in y)
    v,c=discrete(x,y,15,2)
    # Exhaust all candidate grid endpoints independently of the recurrence.
    assert min(x)>=max(y) and v==F(sum(x)-sum(y),120)==F(3,4)
    def contribution(i,j):
        return (j-i)*max(0,8-sum(a<j for a in x)-sum(b>i for b in y))
    candidates=[(contribution(a,b)+contribution(d,e),[a,b,d,e]) for a,b,d,e in comb(range(16),4)]
    best,where=max(candidates)
    assert len(candidates)==3876 and c==F(best,120)==F(29,60)<F(1,2)
    assert discrete((18,24),(0,6),24,2)==(F(3,4),F(5,8))
    return {'value':str(v),'two_segments':str(c),'best_endpoints_over_15':where,'evaluated':len(candidates)}


def analytic():
    # Shifted uniform family. The comparison is an exact integral of a piecewise-linear function.
    count=0
    for N,rho in product(range(1,31),[F(0),F(1,7),F(4,5)]):
        for step in [1,2,3,9,23]:
            a=F(1,(N+1)*step)
            tau=1-rho
            def w(l,u):
                return max(0,tau*(1-max(0,u-a)-max(0,1-a-l)))
            z=sorted(set([F(0),a,1-a,F(1)]))
            area=sum((r-l)*(w(l,l)+w(r,r))/2 for l,r in zip(z,z[1:]))
            assert area==tau*(2*a-a*a)
            c=sum(a*w(i*a,(i+1)*a) for i in range(N))
            assert c==N*tau*a*a
            assert a*N/(1-a)*(area-a*tau)==c
            check_pair(area/tau,c/tau,N)
            count+=1
    for num in range(1,40):
        a=F(num,40)
        # For N=1 the same family is sharp even when a > 1/2.
        assert F(1)-max(0,a-a)-max(0,1-a)==a
        check_pair(2*a-a*a,a*a,1)
        count+=1
    return count


def empirical(results):
    sizes=list(csv.DictReader((results/'sizes.csv').open()))
    count=0
    for r in sizes:
        for key in ('trial4','trial5','trial6','mean'):
            v,c=F(sizes[-1][key])/120,F(r[key])/120
            check_pair(v,c,int(r['N']))
            count+=1
    # Invert the analytic bound with outward rounding to hundredths.
    bounds={}
    for n in (1,3,5):
        c=F(sizes[n-1]['mean'])/120
        assert c<=F(n,(n+1)**2)
        def succeeds(z):
            return (z/120+c/n)**2>=4*c/n
        i=next(i for i in range(12001) if succeeds(F(i,100)))
        assert i>0 and not succeeds(F(i-1,100))
        bounds[str(n)]=str(F(i,100))
    return count,bounds


def strictness():
    from itertools import permutations
    x=[(3,k) for k in (1,2,3)]
    y=[(k,0) for k in (0,1,2)]
    c=[[min(a-i,b-j) for i,j in y] for a,b in x]
    a,b=[1,2,2],[0,0,1]
    assert all(a[i]-b[j]<=c[i][j] for i in range(3) for j in range(3))
    assert sum(a)-sum(b)==4
    perms=[p for p in permutations(range(3)) if sum(c[i][p[i]] for i in range(3))==4]
    assert set(perms)=={(0,1,2),(0,2,1),(1,0,2)}
    adj={i:set() for i in range(6)}
    for p in perms:
        for i,j in enumerate(p):
            adj[i].add(3+j)
            adj[3+j].add(i)
    seen={0}
    for _ in range(6):
        seen|=set().union(*(adj[i] for i in seen))
    assert len(seen)==6
    # Three points each. Compare the optimal one-segment scores.
    score=max(d*max(0,sum(m>=i+d and n>=j+d for m,n in x)+
                        sum(m<=i and n<=j for m,n in y)-3)
              for i,j,d in product(range(4),repeat=3) if i+d<=3 and j+d<=3)
    assert score==3 and discrete(a,b,3,1)==(F(4,9),F(2,9))
    return dict(original='1',scalar='2/3',full='4/3',tight_permutations=len(perms))


def main(results):
    e=0
    for H,n in [(3,3),(4,3),(5,3),(4,4)]:
        records=list(comb(range(H+1),n))
        for x,y in product(records,repeat=2):
            for N in (1,2,3):
                v,c=discrete(x,y,H,N)
                check_pair(v,c,N)
                e+=1
    count,upper=empirical(results)
    print(json.dumps(dict(finite=e,uniform=analytic(),observed=count,upper_days=upper,
                          outside=counterexample(),strict=strictness()),sort_keys=True))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    main(Path(sys.argv[1]))
