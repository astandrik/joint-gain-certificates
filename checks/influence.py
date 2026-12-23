"""Single-row influence, with equal mass within each retained group and fixed trial weights."""
import csv,sys,json
from fractions import Fraction as F
from pathlib import Path
from math import lcm
from signed import getdata,selectors
from analysis import book,corners,save_csv,PRIMARY
from transport import curve,value


def opposite(x,y):
    q=lcm(len(x),len(y))
    a=sorted([l-h for l,h in x]*(q//len(x)))
    b=sorted([l-h for l,h in y]*(q//len(y)),reverse=True)
    means=F(sum(l+h for l,h in x),len(x))-F(sum(l+h for l,h in y),len(y))
    return (means-F(sum(abs(i-j) for i,j in zip(a,b)),q))/2


def by_shift(a,b):
    n,m=len(a),len(b)
    def score(s):
        return m*sum(min(l-s,h) for l,h in a)-n*sum(max(l-s,h) for l,h in b)
    return F(max(score(z) for z in {l-h for l,h in a+b}),n*m)


def run(src,out):
    ref=getdata(src)
    cells=book(src)
    raw={}
    deletions=[]
    for i in (4,5,6):
        x,y=[list(corners(cells[i,name],j==0)) for j,name in enumerate(PRIMARY)]
        a,b=[selectors(ref[i,name],j==0,3,3) for j,name in enumerate(PRIMARY)]
        assert a==x and b==y
        assert by_shift(a,b)==opposite(x,y)
        raw[i]=opposite(x,y)
        for j,group in enumerate((x,y)):
            for index in range(len(group)):
                xx,yy=x.copy(),y.copy()
                (xx if j==0 else yy).pop(index)
                aa=a[:index]+a[index+1:] if j==0 else a
                bb=b[:index]+b[index+1:] if j==1 else b
                signed=opposite(xx,yy)
                assert signed==by_shift(aa,bb)
                direct=value(curve([[min(l-u,h-v) for u,v in yy] for l,h in xx]))
                assert direct==signed
                deletions.append((i,j,signed))
    results=[]
    for include in [(4,5,6),(5,6)]:
        for i,j in [(0,-1)]+[(t,side) for t in include for side in [0,1]]:
            vals=[(s+sum(raw[l] for l in include if l!=t))/len(include)
                  for t,side,s in deletions if t in include and (not i or (i,j)==(t,side))]
            results.append(dict(trials=''.join(map(str,include)),trial_deleted=i or 'any',
                         side=['test','control','any'][j],count=len(vals),
                         low=min(vals),high=max(vals),nonpositive=sum(v<=0 for v in vals)))
    save_csv(out/'influence.csv',results)
    print(json.dumps({'single_deletions':len(deletions),'subsets':len(results)}))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(Path(sys.argv[1]),Path(sys.argv[2]))
