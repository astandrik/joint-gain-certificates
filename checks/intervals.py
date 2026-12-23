"""Check the interval reduction directly on the prices from the LP certificates."""
import csv,json,sys
from pathlib import Path
from fractions import Fraction as F
from math import lcm
from verify_roots import read, single


def price_projection(x,y,plan,retained):
    n,p=len(x),len(y)
    assert 0<retained<=1
    rho=1-retained
    optimum=single(x,y,plan,retained,True)
    a0=F(plan['offset'])
    pots=list(map(F,plan['rowcol']))
    bmin=min(-u for u in pots[n:])
    a=[max(0,a0+v-bmin) for v in pots[:n]]
    t=max(a)
    b=[min(t,-v-bmin) for v in pots[n:]]
    assert t<=120 and min(b)==0
    assert all(int(w)==w for w in a+b)
    t=int(t)
    assert sum(a)/F(n)-sum(b)/F(p)-rho*t==optimum
    if t==0:
        assert optimum==0
        return 0,0,[]
    q=lcm(n,p,retained.denominator)
    cut=int(q*rho)
    aa=sorted(a*(q//n))[:q-cut]
    bb=sorted(b*(q//p))[cut:]
    assert all(bi<=ai for ai,bi in zip(aa,bb))
    assert F(sum(aa)-sum(bb),q)==optimum
    assert a.count(t)*q//n>=cut and b.count(0)*q//p>=cut
    weights={}
    shifts={}
    checked=0
    for r in range(1,t+1):
        hi=[i for i,c in enumerate(a) if c>=r]
        v=tuple(min(x[i][j]-a[i] for i in hi) for j in (0,1))
        shifts[r]=v
        if r>1:
            assert all(k>=l for k,l in zip(v,shifts[r-1]))
        for s in range(r):
            lo=[i for i,c in enumerate(b) if c<=s]
            forced=max(0,F(len(hi),n)+F(len(lo),p)-1-rho)
            covered=sum(ai>=r and bi<=s for ai,bi in zip(aa,bb))
            assert F(covered,q)==forced
            assert all(x[i][k]>=v[k]+r for i in hi for k in (0,1))
            assert all(y[j][k]<=v[k]+s for j in lo for k in (0,1))
            weights[s,r]=(r-s)*covered
            checked+=1
    # Dynamic optimization in the price coordinate with at most N subintervals.
    dp=[0]*(t+1)
    answers=[]
    for _ in range(22):
        prev=dp.copy()
        for r in range(1,t+1):
            dp[r]=max(dp[r-1],max(prev[s]+weights[s,r] for s in range(r)))
        answers.append(F(dp[-1],q))
    return t,checked,answers


def check(base):
    groups=read(base/'data/source.xlsx')
    with (base/'results/sizes.csv').open() as f:
        sizes=list(csv.DictReader(f))
    result={}
    for t in (4,5,6):
        x,y=groups[t,'e1370 25'],groups[t,'N2 25']
        p=json.loads((base/f'audit/lp/full-{t}.json').read_text())['positive']
        L,n,vals=price_projection(x,y,p,F(1))
        differences=[F(row['trial'+str(t)])-v for v,row in zip(vals,sizes)]
        assert len(differences)==22 and all(d>=0 for d in differences)
        result[t]=dict(length=L,intervals=n,agreements=differences.count(0),largest_gap=str(max(differences)))
    return result


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    print(json.dumps(check(Path(sys.argv[1]))))
