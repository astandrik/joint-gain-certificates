"""Conditional sensitivity for the H-span prefix at censoring. No observed date is imputed."""
from fractions import Fraction as F
from pathlib import Path
import csv,sys
from analysis import book,PRIMARY,corners,save_csv,chains
from transport import curve,crossing,value
from signed import getdata,exact

def conservative(L,H,c,test,retain):
    if not c:
        if test:
            return max(0,L-3,H-3),max(0,H-3)
        return L,min(L,H+3)
    if not retain:
        return (max(0,L-3),0) if test else (120,120)
    if test:
        return max(0,L-3,H-3),max(0,H-3)
    return 120,120-max(0,L-3-H-3)


def direct(rows,test,retain):
    ans=[]
    for l,c,h in rows:
        dates=range(max(0,l-3),l+1)
        # At each possible withdrawal age, every integer accumulated prefix
        # meeting its tolerance is tried. Extremize only over the future.
        if c and not retain:
            pt=(min(dates),0) if test else (120,120)
        else:
            pts=[]
            for t in dates:
                for past in range(max(0,h-3),min(t,h+3)+1):
                    if c and not test:
                        pts.append((120,past+120-t))
                    else:
                        pts.append((t,past))
            pick=min if test else max
            pt=tuple(pick(values) for values in zip(*pts))
            assert pt in pts
        ans.append(pt)
    return ans


def shift_table(x,y):
    return [(s,sorted(min(l-s,h) for l,h in x),sorted((max(l-s,h) for l,h in y),reverse=True))
            for s in range(-120,121)]


def report(src,res):
    raw=book(src)
    second=getdata(src)
    info=[]
    allrows=[r for group in raw.values() for r in group]
    chosen=[r for (k,name),group in raw.items() if name in PRIMARY for r in group]
    test,ctrl=[[r for (k,arm),grp in raw.items() if arm==label for r in grp if r[2]] for label in PRIMARY]
    assert (len(test),len(ctrl))==(10,7)
    assert min(h for l,h,c in test)==9 and max(l-h for l,h,c in ctrl)==2
    for is_test,arm in [(True,test),(False,ctrl)]:
        for r in arm:
            broad=conservative(*r,is_test,False)
            prefix=conservative(*r,is_test,True)
            assert prefix[0]==broad[0]
            assert (prefix[1]>broad[1] if is_test else prefix[1]==broad[1])
    for name,rows in [('all',allrows),('worked',chosen)]:
        ch=[r for r in rows if r[2]]
        info.append(dict(subset=name,records=len(rows),max_age=max(r[0] for r in rows),censored=len(ch),
                         positive_H=sum(r[1]>0 for r in ch),above_3=sum(r[1]>3 for r in ch),
                         min_H_censored=min(r[1] for r in ch),max_H_censored=max(r[1] for r in ch)))
    with (res/'summary.csv').open() as f: sm=list(csv.DictReader(f))
    current=next(r for r in sm if (r['test'],r['control'])==PRIMARY)
    for key in ('days','net','integral','gap','first_nonpositive_signed'):
        assert sum(F(r[key])>=F(current[key]) for r in sm)==1
    vals=[]
    for retain in (False,True):
        plans={}
        for t in (4,5,6):
            x,y=[[conservative(*r,i==0,retain) for r in raw[t,name]] for i,name in enumerate(PRIMARY)]
            xx,yy=[direct(second[t,name],i==0,retain) for i,name in enumerate(PRIMARY)]
            assert (x,y)==(xx,yy)
            signed=[[min(l-a,h-b) for a,b in y] for l,h in x]
            gain=curve([[max(0,a) for a in r] for r in signed])
            assert value(gain)==chains(x,y)[0][-1]
            axis=shift_table(xx,yy)
            plans[t]=(value(gain),curve(signed),axis)
        for omit in (0,4,5,6):
            on=[r for k,r in plans.items() if k!=omit]
            p=[r[1] for r in on]
            root=crossing(p)
            avg=lambda z: sum(z)/len(on)
            s=avg(value(r) for r in p)
            assert s==avg(exact(r[2],F(0))[0] for r in on)
            v=avg(exact(r[2],root)[0] for r in on)
            assert (root==0 and v<=0) or (root>0 and v==0)
            if 0<root<1:
                assert avg(exact(r[2],root+F(1,10**6))[0] for r in on)<0
            vals.append(dict(model='prefix' if retain else 'broad',omit=omit,positive=avg(r[0] for r in on),
                             signed=s,first_nonpositive_signed=root))
    save_csv(res/'censoring.csv',info)
    save_csv(res/'prefix.csv',vals)
    print(info,vals[:1],vals[4:6])


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    report(Path(sys.argv[1]),Path(sys.argv[2]))
