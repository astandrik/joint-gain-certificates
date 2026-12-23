"""Minimum cost against retained mass by integer shortest augmenting paths."""
from fractions import Fraction
from heapq import heappop, heappush
from math import lcm


def curve(costs):
    n,p=len(costs),len(costs[0])
    q=lcm(n,p)
    start=n+p
    end=start+1
    residual=[[] for _ in range(end+1)]
    def arc(i,j,capacity,cost):
        a=[j,capacity,cost,None]
        b=[i,0,-cost,a]
        a[3]=b
        residual[i].append(a)
        residual[j].append(b)
    offset=min(0,min(map(min,costs)))
    for i in range(n):
        arc(start,i,q//n,0)
        for j in range(p):
            arc(i,n+j,q+1,costs[i][j]-offset)
    for j in range(p):
        arc(n+j,end,q//p,0)
    price=[0]*len(residual)
    segments=[]
    amount=0
    while amount<q:
        prev=[None]*len(residual)
        dist=[float('inf')]*len(residual)
        dist[start]=0
        heap=[(0,start)]
        while heap:
            v,i=heappop(heap)
            if v!=dist[i]:
                continue
            for edge in residual[i]:
                j,c,w,_=edge
                if c:
                    d=v+w+price[i]-price[j]
                    assert d>=v
                    if d<dist[j]:
                        dist[j]=d
                        prev[j]=(i,edge)
                        heappush(heap,(d,j))
        assert all(isinstance(d,int) for d in dist)
        price=[a+b for a,b in zip(price,dist)]
        j=end
        delta=q-amount
        path=[]
        while j!=start:
            j,a=prev[j]
            delta=min(delta,a[1])
            path.append(a)
        marginal=price[end]-price[start]+offset
        assert sum(e[2] for e in path)==marginal-offset
        assert not segments or marginal>=segments[-1][0]
        assert delta>0
        for e in path:
            e[1]-=delta
            e[3][1]+=delta
        amount+=delta
        if segments and segments[-1][0]==marginal:
            segments[-1][1]+=delta
        else:
            segments.append([marginal,delta])
    assert sum(c for _,c in segments)==q
    # Forward and reverse residual prices certify the final plan.
    assert all(w+price[i]-price[j]>=0 for i,g in enumerate(residual) for j,c,w,_ in g if c)
    direct=sum((w+offset)*rev[1] for g in residual[:n] for j,_,w,rev in g if n<=j<start)
    assert direct==sum(s*c for s,c in segments)
    return q,segments


def value(plan,rho=0,cap=None):
    q,seg=plan
    keep=q*(1-Fraction(rho))
    assert 0<=keep<=q
    out=0
    for s,c in seg:
        v=min(keep,c)
        out+=v*(s if cap is None else min(s,cap))
        keep-=v
        if keep==0:
            break
    return Fraction(out,q)


def crossing(plans):
    """First common omission fraction producing a nonpositive mean. This is 0 if the baseline is already nonpositive."""
    breaks={Fraction(0),Fraction(1)}
    for q,seg in plans:
        mass=q
        for _,c in seg:
            mass-=c
            breaks.add(Fraction(mass,q))
    prev=Fraction(0)
    last=sum(value(p,prev) for p in plans)
    if last<=0:
        return prev
    for t in sorted(breaks)[1:]:
        now=sum(value(p,t) for p in plans)
        if now<=0:
            return prev+(t-prev)*last/(last-now)
        prev,last=t,now
    raise AssertionError('missing crossing')
