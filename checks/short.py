"""Optimize short diagonal certificates. Cap equals the width of the whole box."""
import csv,sys
from fractions import Fraction as F
from pathlib import Path
from analysis import book,corners,orthants,PRIMARY,save_csv,T


def best(X,Y):
    A,B,L,H,q=orthants(X,Y)
    assert max(L,H)<=T and all(0<=h<=l<=T for l,h in X+Y)
    candidates={}
    for i in range(1,L+1):
        for j in range(1,min(H,i)+1):
            choices=[]
            # B[a+1,b+1] counts controls with BOTH coordinates <=(a,b).
            for d in range(1,j+1):
                w=A[i][j]+B[i-d+1][j-d+1]-q
                if w<=0:
                    break
                choices.append((i-d,j-d,d*w))
            if choices:
                candidates[i,j]=choices
    previous=[[(0,()) for j in range(H+1)] for i in range(L+1)]
    for n in range(1,T+1):
        nxt=[[(0,()) for j in range(H+1)] for i in range(L+1)]
        for i in range(1,L+1):
            for j in range(1,H+1):
                opt=max(nxt[i-1][j],nxt[i][j-1])
                for u,v,reward in candidates.get((i,j),()):
                    prior,seq=previous[u][v]
                    if prior+reward>opt[0]:
                        opt=(prior+reward,seq+((u,v,i,j),))
                nxt[i][j]=opt
        if all(a[0]==b[0] for aa,bb in zip(previous,nxt) for a,b in zip(aa,bb)):
            return
        total,seq=nxt[L][H]
        assert len(seq)<=n
        yield F(total,q),seq
        previous=nxt


def witness(trial,N,X,Y,total,seq):
    rows=[]
    a,b=0,0
    val=F(0)
    for u,v,i,j in seq:
        assert a<=u and b<=v and i-u==j-v>0 and v<=u and j<=i
        ax=sum(l>=i and h>=j for l,h in X)
        by=sum(l<=u and h<=v for l,h in Y)
        gain=(i-u)*(F(ax,len(X))+F(by,len(Y))-1)
        assert gain>0
        val+=gain
        rows.append(dict(trial=trial,N=N,start_L=u,start_H=v,end_L=i,end_H=j,
                         days=i-u,test_above=ax,test_n=len(X),control_below=by,control_n=len(Y),contribution=gain))
        a,b=i,j
    assert val==total
    return rows


def run(src,out):
    cohort=book(src)
    full={}
    with (out/'trials.csv').open() as f:
        for r in csv.DictReader(f):
            if (r['test'],r['control'])==PRIMARY:
                full[int(r['trial'])]=F(r['days'])
    rows=[]
    paths={}
    for t in [4,5,6]:
        x,y=[list(corners(cohort[t,g],i==0)) for i,g in enumerate(PRIMARY)]
        paths[t]=list(best(x,y))
        assert paths[t][-1][0]==full[t]
        for k,(value,seq) in enumerate(paths[t],1):
            rows+=witness(t,k,x,y,value,seq)
        print(t,'saturation',next(i for i,(v,_) in enumerate(paths[t],1) if v==full[t]))
    tab=[]
    for k in range(max(len(p) for p in paths.values())):
        vals=[p[min(k,len(p)-1)][0] for p in paths.values()]
        ave=sum(vals)/3
        tab.append(dict(N=k+1,trial4=vals[0],trial5=vals[1],trial6=vals[2],
                        mean=ave,ratio=3*ave/sum(full.values())))
    save_csv(out/'sizes.csv',tab)
    save_csv(out/'segments.csv',rows)
    print('95 percent at',next(r['N'] for r in tab if r['ratio']>=F(95,100)))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(Path(sys.argv[1]),Path(sys.argv[2]))
