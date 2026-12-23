"""Rebuild the secondary analysis from Source Data, without network or solvers."""
import argparse, csv, hashlib, json, sys, zipfile
from collections import defaultdict
from fractions import Fraction as F
from math import lcm
from pathlib import Path
from xml.etree import ElementTree as ET
from transport import curve, value, crossing

EXPECTED='6d3855d74fc17f9103b75a19ffd691fb5e41b13a6ea8809bed27b57c5b2b80fa'
T=120
PRIMARY=('e1370 25','N2 25')


def book(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==EXPECTED, 'unrecognized workbook version'
    data=defaultdict(list)
    with zipfile.ZipFile(path) as z:
        ss=[''.join(i.itertext()) for i in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open('xl/worksheets/sheet1.xml') as stream:
            for _,r in ET.iterparse(stream,events=['end']):
                if not r.tag.endswith('}row'):
                    continue
                d={c.get('r').rstrip('0123456789'):ss[int(c.findtext('{*}v'))] if c.get('t')=='s' else c.findtext('{*}v','') for c in r}
                if r.get('r')=='1':
                    assert [d[c] for c in "ABCDEF"]==['Trial','Cohort','Lifespan (days since L4)','Frequency (number of individuals)','Censor (1)','H-span (days)']
                elif d.get('A') in ('4','5','6'):
                    assert d['D']=='1' and d['E'] in ('0','1')
                    l,h,c=map(int,[d['C'],d['F'],d['E']])
                    assert 0<=h<=l<=T
                    data[int(d['A']),d['B']].append((l,h,c))
                r.clear()
    assert len(data)==72 and sum(map(len,data.values()))==2600
    return data


def corners(group,treated,delay=3,tol=3):
    for l,h,c in group:
        if c:
            yield (max(0,l-delay),0) if treated else (T,T)
        elif treated:
            hh=max(0,h-tol)
            yield max(l-delay,hh),hh
        else:
            yield l,min(l,h+tol)


def orthants(X,Y):
    n,p=len(X),len(Y)
    q=lcm(n,p)
    # A[a][b] counts X >= (a,b), B[a][b] counts Y < (a,b), in units of 1/q.
    L,H=map(max,zip(*X))
    A=[[0]*(H+2) for _ in range(L+2)]
    B=[[0]*(H+2) for _ in range(L+2)]
    for l,h in X:
        A[l][h]+=q//n
    for l,h in Y:
        if l<L and h<H:
            B[l+1][h+1]+=q//p
    for l in range(L,0,-1):
        for h in range(H,0,-1):
            A[l][h]+=A[l+1][h]+A[l][h+1]-A[l+1][h+1]
    for l in range(1,L+1):
        for h in range(1,H+1):
            B[l][h]+=B[l-1][h]+B[l][h-1]-B[l-1][h-1]
    return A,B,L,H,q


def chains(X,Y,drop=F(0)):
    A,B,L,H,q=orthants(X,Y)
    top=min(L,H)
    gap=q*(drop.denominator+drop.numerator)
    den=q*drop.denominator
    # States use original coordinates. Outside the bounding rectangle all weights vanish.
    nodes=[]
    lower,upper=H+1,0
    for i in range(1,L+1):
        row=[(j,(A[i][j]+B[i][j])*drop.denominator-gap) for j in range(1,H+1)
             if (A[i][j]+B[i][j])*drop.denominator>gap]
        if row:
            nodes.append((i,row))
            lower=min(lower,row[0][0])
            upper=max(upper,row[-1][0])
    vals=[0]
    if nodes:
        # Delete empty rows. Keep the relative ordering of column indices.
        prev=[[0]*(upper+1) for _ in range(len(nodes)+1)]
        for k in range(min(len(nodes),upper-lower+1)):
            cur=[[0]*(upper+1)]
            for idx,(_,row) in enumerate(nodes):
                acc=cur[-1].copy()
                before=prev[idx]
                for j,w in row:
                    acc[j]=max(acc[j],before[j-1]+w)
                for j in range(lower+1,upper+1):
                    if acc[j-1]>acc[j]:
                        acc[j]=acc[j-1]
                cur.append(acc)
            vals.append(cur[-1][-1])
            if cur==prev:
                break
            prev=cur
    vals.extend([vals[-1]]*(T+1-len(vals)))
    # Separately minimize P(minimum difference > d), shifting each threshold by d.
    pointwise=[]
    for d in range(top):
        best=0
        for i,row in nodes:
            if i>d:
                for j,_ in row:
                    if j>d:
                        best=max(best,(A[i][j]+B[i-d][j-d])*drop.denominator-gap)
        pointwise.append(best)
        if not best:
            break
    return [F(v,den) for v in vals],F(sum(pointwise),den)


def contrasts():
    for temp in (15,20,25):
        for suffix in ('',' carb'):
            for variant in ('m577','e1368','e1370'):
                yield (f'{variant} {temp}{suffix}',f'N2 {temp}{suffix}')
        for strain in ('N2','m577','e1368','e1370'):
            yield (f'{strain} {temp} carb',f'{strain} {temp}')


def mean(vals):
    return sum(vals,F(0))/len(vals)


def save_csv(path,rows):
    with path.open('x',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def analyze(data,test,control,trial,delay=3,tol=3,deep=False):
    g,k=data[trial,test],data[trial,control]
    X=list(corners(g,True,delay,tol))
    Y=list(corners(k,False,delay,tol))
    signed=[[min(a-c,b-d) for c,d in Y] for a,b in X]
    raw=curve(signed)
    gain=curve([[max(0,v) for v in row] for row in signed])
    chain,integral=chains(X,Y)
    assert all(val==value(gain,0,cap) for cap,val in enumerate(chain))
    assert all(chain[j+1]-chain[j]<=chain[j]-chain[j-1] for j in range(1,T))
    assert chain[-1]>=integral
    if deep:
        for r in [F(1,20),F(1,10),F(1,5),F(1,4),F(1,2)]:
            chk=chains(X,Y,r)[0]
            prev=F(0)
            for cap,score in enumerate(chain):
                prev=max(prev,score-r*cap)
                assert chk[cap]==prev==value(gain,r,cap)
            for cap in [1,4,12,60]:
                fresh=curve([[min(cap,max(0,v)) for v in row] for row in signed])
                assert value(fresh,r)==chk[cap]
    rec=dict(test=test,control=control,trial=trial,nx=len(g),ny=len(k),
             cx=sum(x[2] for x in g),cy=sum(x[2] for x in k),
             days=chain[-1],integral=integral,net=value(raw),positive_trial_zero=chain[1],
             first_nonpositive_signed=crossing([raw]))
    return rec,gain,raw,chain


def run(path,out):
    data=book(path)
    out.mkdir(exist_ok=False,parents=True)
    allrows,summary,curves,breaks,series=[],[],[],[],[]
    sensitivities=[]
    for test,control in contrasts():
        main=(test,control)==PRIMARY
        trial_results=[analyze(data,test,control,i,deep=main) for i in (4,5,6)]
        rows,positive,signed,caps=zip(*trial_results)
        allrows.extend(rows)
        d=dict(test=test,control=control)
        for key in ('days','integral','net'):
            d[key]=mean([r[key] for r in rows])
        d['mean_of_trial_zeros']=mean([r['positive_trial_zero'] for r in rows])
        d['gap']=d['days']-d['integral']
        d['positive_mean_zero']=crossing(positive)
        d['first_nonpositive_signed']=crossing(signed)
        d['worst_net']=min(r['net'] for r in rows)
        summary.append(d)
        if not main:
            continue
        for i,row in enumerate(rows):
            for m in range(T+1):
                curves.append(dict(trial=row['trial'],cap=m,full=caps[i][m],
                                   slope=caps[i][m]-caps[i][m-1] if m else 0))
            for variant,plan in [('gain',positive[i]),('signed',signed[i])]:
                for s,c in plan[1]:
                    breaks.append(dict(trial=row['trial'],cost=variant,slope=s,weight=F(c,plan[0])))
        rates=sorted(set([F(0),F(1,20),F(1,10),F(1,5),F(1,4),F(1,2),d['first_nonpositive_signed'],d['positive_mean_zero']]+[r['positive_trial_zero'] for r in rows]))
        for rho in rates:
            v=[value(p,rho) for p in positive]
            w=[value(p,rho) for p in signed]
            series.append(dict(rho=rho,gain=mean(v),net=mean(w),retained_gain=mean(v)/(1-rho),
                               retained_net=mean(w)/(1-rho),g4=v[0],g5=v[1],g6=v[2],n4=w[0],n5=w[1],n6=w[2]))
        for g,e in [(0,0),(3,0),(3,3),(3,6)]:
            alt=trial_results if (g,e)==(3,3) else [analyze(data,test,control,i,g,e) for i in (4,5,6)]
            for omit in [0,4,5,6]:
                pick=[i for i in alt if i[0]['trial']!=omit]
                sensitivities.append(dict(delay=g,tol=e,omit=omit,
                                      days=mean([i[0]['days'] for i in pick]),
                                      net=mean([i[0]['net'] for i in pick]),
                                      first_nonpositive_signed=crossing([i[2] for i in pick]),
                                      positive_mean_zero=crossing([i[1] for i in pick])))
    for name,rows in [('trials',allrows),('summary',summary),('caps',curves),('slopes',breaks),
                      ('trimming',series),('sensitivity',sensitivities)]:
        save_csv(out/(name+'.csv'),rows)
    print(json.dumps({'comparisons':len(summary),'trials':len(allrows),'strict_gaps':sum(r['gap']>0 for r in summary),
                      'positive_net':sum(r['net']>0 for r in summary),'positive_all_trials':sum(r['worst_net']>0 for r in summary),
                      'source_records':sum(map(len,data.values()))},sort_keys=True))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('book',type=Path)
    p.add_argument('new_output',type=Path)
    args=p.parse_args()
    run(args.book,args.new_output)
