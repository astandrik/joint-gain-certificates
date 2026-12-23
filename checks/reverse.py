"""Verify all short certificates from independent counts and a backwards DP."""
from pathlib import Path
from collections import defaultdict
from fractions import Fraction as F
from math import lcm
from csv import DictReader
from signed import getdata,selectors
import sys,json


def reverse(xx,yy,limits):
    n,m=len(xx),len(yy)
    q=lcm(n,m)
    # Enumerate both triangles of the grid. Possible ends are bounded by a test atom.
    l=max(x[0] for x in xx)
    h=max(x[1] for x in xx)
    nx=[[sum(a>=i and b>=j for a,b in xx) for j in range(h+1)] for i in range(l+1)]
    ny=[[sum(a<=i and b<=j for a,b in yy) for j in range(h+1)] for i in range(l+1)]
    table={}
    for i in range(l):
        for j in range(h):
            cand=[]
            for length in range(1,min(l-i,h-j)+1):
                gain=length*(q//m*ny[i][j]+q//n*nx[i+length][j+length]-q)
                if gain>0:
                    cand.append((i+length,j+length,gain))
            if cand:
                table[i,j]=cand
    dp=[[0]*(h+1) for i in range(l+1)]
    for _ in range(limits):
        new=[[0]*(h+1) for i in range(l+1)]
        for i in reversed(range(l)):
            for j in reversed(range(h)):
                v=max(new[i+1][j],new[i][j+1])
                for u,w,k in table.get((i,j),()):
                    v=max(v,dp[u][w]+k)
                new[i][j]=v
        dp=new
        yield F(dp[0][0],q)


def main(src,out):
    data=getdata(src)
    with (out/'sizes.csv').open() as f: sizes=list(DictReader(f))
    with (out/'segments.csv').open() as f: rows=list(DictReader(f))
    certs=defaultdict(list)
    for entry in rows:
        certs[int(entry['trial']),int(entry['N'])].append(entry)
    counts=0
    for trial in (4,5,6):
        x=selectors(data[trial,'e1370 25'],True,3,3)
        y=selectors(data[trial,'N2 25'],False,3,3)
        vals=list(reverse(x,y,len(sizes)))
        prev=F(0)
        for N,(r,val) in enumerate(zip(sizes,vals),1):
            assert int(r['N'])==N and val==F(r['trial'+str(trial)])
            relevant=certs.get((trial,N))
            if not relevant:
                assert val==prev
                continue
            L=H=0
            assert 0<len(relevant)<=N
            check=0
            for e in relevant:
                a,b,u,v,days,nx,n,ny,m=[int(e[field]) for field in
                ('start_L','start_H','end_L','end_H','days','test_above','test_n','control_below','control_n')]
                assert a>=L and b>=H and u-a==v-b==days>0 and n==len(x) and m==len(y)
                assert nx==sum(l>=u and h>=v for l,h in x)
                assert ny==sum(l<=a and h<=b for l,h in y)
                c=days*max(F(0),F(nx,n)+F(ny,m)-1)
                assert c==F(e['contribution'])
                check+=c
                L,H=u,v
                counts+=1
            assert check==val
            prev=val
    for r in sizes:
        v=[F(r['trial'+i]) for i in '456']
        assert sum(v)/3==F(r['mean']) and F(r['ratio'])==F(r['mean'])/F(sizes[-1]['mean'])
    print(json.dumps(dict(cells=counts,all_values=3*len(sizes),first_95=next(int(r['N']) for r in sizes if F(r['ratio'])>=F(19,20)))))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
