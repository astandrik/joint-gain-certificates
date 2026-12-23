"""Independent, one-problem maximal retained-mass calculation and exact certificates.

Uses only lp_reader.py next to this file. No manuscript solver is imported.
All numbers behind the LP certificate checks are rational.
"""
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import sys, json, subprocess, csv, itertools
import numpy as np
from scipy.sparse import coo_matrix,bmat,csr_matrix,block_diag,hstack,vstack
from scipy.optimize import linprog

def cost(x,y,g=3,e=3):
    X,Y=[],[]
    for _,L,H,c in x:
        h=0 if c else max(0,H-e)
        X.append((max(L-g,h),h))
    for _,L,H,c in y:
        Y.append((120,120) if c else (L,min(L,H+e)))
    return np.array([[min(l-a,h-b) for a,b in Y] for l,h in X],dtype=np.int64)

def margins(n,m):
    q=n*m
    ij=np.arange(q)
    ix=np.r_[ij//m,n+ij%m]
    return coo_matrix((np.ones(2*q),(ix,np.r_[ij,ij])),shape=(n+m,q)).tocsr()

def solve(c,upper,ub,eq,b):
    z=linprog(c,A_ub=upper,b_ub=ub,A_eq=eq,b_eq=b,method='highs-ds')
    assert z.success,z.message
    return z

def rat(x):
    z=F(float(x)).limit_denominator(100000)
    assert abs(float(z)-x)<1e-7
    return z

def primal(mat,t):
    n,m=mat.shape
    scale=lcm(n,m,t.denominator)
    supply=np.r_[np.full(n,scale//n),np.full(m,scale//m)]
    z=solve(mat.ravel(),margins(n,m),supply,np.ones((1,n*m)),[int(t*scale)])
    a=np.rint(z.x).astype(np.int64).reshape((n,m))
    assert (a>=0).all() and int(a.sum())==t*scale
    assert max(a.sum(axis=1))<=scale//n and max(a.sum(axis=0))<=scale//m
    # Exact dual certificate for minimum transport cost at the specified mass.
    dual=[rat(v) for v in z.ineqlin.marginals]
    h=rat(z.eqlin.marginals[0])
    assert max(dual)<=0
    assert all(dual[i]+dual[n+j]+h<=int(mat[i,j]) for i,j in np.ndindex(n,m))
    val=F(sum(int(c)*int(d) for c,d in zip(mat.flat,a.flat)),scale)
    assert val==sum(dual[:n])/n+sum(dual[n:])/m+h*t
    return val,dict(shape=[n,m],scale=scale,edges=[[int(i),int(j),int(a[i,j])] for i,j in zip(*np.nonzero(a))],
                    rowcol=list(map(str,dual)),offset=str(h))

def directly(mats):
    # One LP. All plans have the SAME retained mass t. Maximize t subject
    # to the sum of signed costs being <=0 and both marginals capped.
    widths=sum(c.size for c in mats)
    cap=block_diag([margins(*c.shape) for c in mats],format='csr')
    cap=hstack([cap,csr_matrix((cap.shape[0],1))],format='csr')
    objective=np.r_[np.zeros(widths),-1.]
    trial=block_diag([np.ones((1,c.size)) for c in mats])
    trial=hstack([trial,-np.ones((len(mats),1))],format='csr')
    last=np.r_[np.concatenate([c.ravel() for c in mats]),0.]
    caps=[F(1,x) for mat in mats for x in mat.shape for _ in range(x)]
    result=solve(objective,vstack([cap,last],format='csr'),
                 [float(a) for a in caps]+[0.],trial,np.zeros(len(mats)))
    # Dual for minimizing -t. The -1 coefficient is dualized as -sum(z_t).
    b=[rat(v) for v in result.ineqlin.marginals]
    z=[rat(v) for v in result.eqlin.marginals]
    assert max(b)<=0 and sum(z)>=1
    u=0
    for num,mat in enumerate(mats):
        n,m=mat.shape
        for i,j in np.ndindex(n,m):
            assert b[u+i]+b[u+n+j]+z[num]+b[-1]*int(mat[i,j])<=0
        u+=n+m
    t=-sum(v*w for v,w in zip(b[:-1],caps))
    assert 0<=t<=1 and abs(float(t)+result.fun)<1e-7
    # Exact attainability at the candidate t. Integer-scaled separate LPs.
    plans=[primal(m,t) for m in mats]
    v=sum(d[0] for d in plans)
    assert v<=0 and (v==0 or t==1)
    return dict(omitted=str(1-t),retained=str(t),optimum_sum=str(v),
                witnesses=[x[1] for x in plans],duals=list(map(str,b)),equalities=list(map(str,z)))

def grid():
    for t in (15,20,25):
        for g in ('m577','e1368','e1370'):
            for flag in ('',' carb'):
                yield (f'{g} {t}{flag}',f'N2 {t}{flag}')
        for g in ('N2','m577','e1368','e1370'):
            yield (f'{g} {t} carb',f'{g} {t}')

def tail_sum(mat):
    """Independent minimum mass above each strict threshold from integer max flows."""
    from scipy.sparse.csgraph import maximum_flow
    n,m=mat.shape
    q=lcm(n,m)
    src=n+m
    dst=src+1
    capacities=np.zeros((dst+1,dst+1),dtype=np.int32)
    capacities[src,:n]=q//n
    capacities[n:src,dst]=q//m
    residual=0
    # For a < min(d) the code still includes the empty free graph.
    for a in range(max(0,int(mat.max()))):
        capacities[:n,n:src]=(mat<=a)*q
        g=csr_matrix(capacities)
        opt=maximum_flow(g,src,dst,method='dinic')
        z=int(opt.flow_value)
        flow=opt.flow.toarray()
        assert 0<=z<=q and (flow<=capacities).all() and (flow.T==-flow).all()
        assert int(flow[src].sum())==z and all(flow[i].sum()==0 for i in range(src))
        residual+=q-z
        if z==q:
            break
    return F(residual,q)


def boundary_witness(mats,gain,omit):
    """Feasible plans at both ends of a supporting line and a full-mass pair."""
    endpoints={0:('5/36','5/33'),4:('0','1/48'),5:('3/11','11/35'),6:('1/12','5/36')}
    r=F(gain['omitted'])
    price=-F(gain['duals'][-1])
    ans={}
    for tag,r_ in zip(['left','right'],map(F,endpoints[omit])):
        sols=[primal(mat,1-r_) for mat in mats]
        assert sum(p[0] for p in sols)==(r-r_)/price
        assert (r_<r if tag=='left' else r_>r)
        ans[tag]=dict(rho=str(r_),pairs=[p[1] for p in sols])
    return ans


def all_results(source,out,reader):
    command=[reader,'-IB',str(Path(__file__).with_name('lp_reader.py')),str(source)]
    raw=json.loads(subprocess.check_output(command,text=True))
    ids=['4','5','6']
    totals={t:[sum(map(len,raw[t].values())),sum(a[3] for z in raw[t].values() for a in z)] for t in ids}
    assert totals=={'4':[835,110],'5':[856,85],'6':[909,100]}
    sample=('e1370 25','N2 25')
    results={}
    full=[]
    for x,y in grid():
        mats=[cost(raw[t][x],raw[t][y]) for t in ids]
        for t,mat in zip(ids,mats):
            s,netcert=primal(mat,F(1))
            p,positivecert=primal(mat.clip(min=0),F(1))
            integral=tail_sum(mat)
            if (x,y)==sample:
                (out/f'full-{t}.json').write_text(json.dumps(dict(net=netcert,positive=positivecert),separators=(',',':'))+'\n')
            full.append(dict(test=x,control=y,trial=t,net=str(s),days=str(p),integral=str(integral)))
        result=directly(mats)
        results[x+'|'+y]=result['omitted']
    detail=[]
    for g,e in [(3,3),(0,0),(3,0),(3,6)]:
        for omit in [0,4,5,6]:
            mats=[cost(raw[t][sample[0]],raw[t][sample[1]],g,e) for t in ids if int(t)!=omit]
            result=directly(mats)
            detail.append([g,e,omit,result['omitted']])
            if (g,e)==(3,3):
                result['endpoints']=boundary_witness(mats,result,omit)
                (out/f'root-{omit}.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    stronger=[]
    prefix_mats=[]
    for t in ids:
        x,y=raw[t][sample[0]],raw[t][sample[1]]
        xpoints=[(max(l-3,h-3,0),max(0,h-3)) for _,l,h,c in x]
        ypoints=[]
        for _,l,h,flag in y:
            if not flag:
                ypoints.append((l,min(l,h+3)))
            else:
                possibilities=[120-r+min(r,h+3) for r in range(max(0,l-3,h-3),l+1)]
                ypoints.append((120,max(possibilities)))
        prefix_mats.append(np.array([[min(a-c,b-d) for c,d in ypoints] for a,b in xpoints]))
    for omit in [0,4,5,6]:
        pm=[a for t,a in zip(ids,prefix_mats) if int(t)!=omit]
        signed=sum(primal(m,F(1))[0] for m in pm)/len(pm)
        pos=sum(primal(m.clip(min=0),F(1))[0] for m in pm)/len(pm)
        strongest=directly(pm)
        stronger.append([omit,str(pos),str(signed),strongest['omitted']])
    return dict(cohorts=totals,root=results,sensitivity=detail,trials=full,prefix=stronger)

def compare(r,tables):
    def read(f):
        with (tables/(f+'.csv')).open() as stream:
            return list(csv.DictReader(stream))
    ref={a['test']+'|'+a['control']:a['first_nonpositive_signed'] for a in read('summary')}
    assert len(ref)==30 and ref==r['root']
    variants=[[int(s[k]) for k in ('delay','tol','omit')]+[s['first_nonpositive_signed']] for s in read('sensitivity')]
    assert len(variants)==16 and sorted(variants)==sorted(r['sensitivity'])
    expected=[{k:d[k] for k in ['test','control','trial','net','days','integral']} for d in read('trials')]
    key=lambda a:(a['test'],a['control'],a['trial'])
    assert len(expected)==90 and sorted(expected,key=key)==sorted(r['trials'],key=key)
    expected=[[int(a['omit']),a['positive'],a['signed'],a['first_nonpositive_signed']]
               for a in read('prefix') if a['model']=='prefix']
    assert len(expected)==4 and expected==r['prefix']
    print('PASS: 90 signed, 90 positive-part, 90 separate-tail optima, 30 joint roots and 16 sensitivity rows.')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    root=Path(sys.argv[1])
    out=Path(sys.argv[2])
    out.mkdir(exist_ok=False)
    results=all_results(root/'data/source.xlsx',out,sys.argv[3])
    (out/'replication.json').write_text(json.dumps(results,indent=1)+'\n')
    compare(results,root/'results')
