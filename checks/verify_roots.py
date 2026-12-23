"""Check joint optimality for the four central breakpoints using integer and rational arithmetic."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
import csv, json, hashlib, sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def read(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='6d3855d74fc17f9103b75a19ffd691fb5e41b13a6ea8809bed27b57c5b2b80fa'
    with ZipFile(path) as z:
        strs=[''.join(a.itertext()) for a in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        groups={(trial,name):[] for trial in (4,5,6) for name in ('e1370 25','N2 25')}
        for row in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//{*}row')[1:]:
            cells={c.get('r').rstrip('0123456789'):c.findtext('{*}v') for c in row}
            if cells.get('A') not in ('4','5','6'):
                continue
            key=(int(cells['A']),strs[int(cells['B'])])
            if key not in groups:
                continue
            life,fr,c,h=map(int,[cells[k] for k in 'CDEF'])
            assert 0<=h<=life<=120 and c in (0,1) and fr==1
            if key[1]=='N2 25':
                end=(120,120) if c else (life,min(life,h+3))
            else:
                end=(max(0,life-3),0 if c else max(0,h-3))
            assert end[0]>=end[1]
            groups[key].append(end)
    assert [len(v) for v in groups.values()]==[33,35,36,35,48,36]
    return groups


def single(x,y,p,retained,positive=False):
    n,m=len(x),len(y)
    q=p['scale']
    assert p['shape']==[n,m] and type(q)==int and q>0 and 0<retained<=1
    a,b=Counter(),Counter()
    val=0; cells=set()
    def cost(i,j):
        v=min(x[i][0]-y[j][0],x[i][1]-y[j][1])
        return max(0,v) if positive else v
    for i,j,h in p['edges']:
        assert all(type(t)==int for t in (i,j,h)) and 0<=i<n and 0<=j<m and h>0
        assert (i,j) not in cells
        cells.add((i,j))
        a[i]+=h; b[j]+=h
        val+=h*cost(i,j)
    assert sum(a.values())==sum(b.values())==q*retained
    assert n*max(a.values())<=q and m*max(b.values())<=q
    v=[F(t) for t in p['rowcol']]
    p0=F(p['offset'])
    assert len(v)==n+m and max(v)<=0
    assert all(v[i]+v[n+j]+p0<=cost(i,j) for i in range(n) for j in range(m))
    assert F(val,q)==p0*retained+sum(v[:n])/n+sum(v[n:])/m
    return F(val,q)


def verify(groups,omit,certificate):
    trials=[k for k in (4,5,6) if k!=omit]
    mass=F(certificate['retained'])
    assert 0<mass<1 and 1-mass==F(certificate['omitted'])
    signs=[F(v) for v in certificate['duals']]
    price=-signs.pop()
    eq=[F(v) for v in certificate['equalities']]
    assert price>0 and all(b<=0 for b in signs) and sum(eq)==1
    assert len(eq)==len(trials)==len(certificate['witnesses'])
    total=bound=0
    for t,p,z in zip(trials,certificate['witnesses'],eq):
        x=groups[t,'e1370 25']
        y=groups[t,'N2 25']
        n,m=len(x),len(y)
        total+=single(x,y,p,mass)
        a,b=signs[:n],signs[n:n+m]
        signs=signs[n+m:]
        assert len(a)==n and len(b)==m
        assert all(a[i]+b[j]+z<=price*min(xx[0]-yy[0],xx[1]-yy[1])
                   for i,xx in enumerate(x) for j,yy in enumerate(y))
        bound+=sum(a)/n+sum(b)/m
    assert not signs and bound==-mass and total==F(certificate['optimum_sum'])==0
    # For any common mass t we obtain price * sum(costs) >= t - mass.
    # At two further masses the same linear minorant is attained. Mixing
    # feasible plans proves exactness on the entire bracket including its root.
    ends=[]
    for tag in ('left','right'):
        e=certificate['endpoints'][tag]
        t2=1-F(e['rho'])
        assert 0<t2<=1 and (t2>mass if tag=='left' else t2<mass)
        assert len(e['pairs'])==len(trials)
        obj=sum(single(groups[t,'e1370 25'],groups[t,'N2 25'],p,t2)
                for t,p in zip(trials,e['pairs']))
        assert price*obj==t2-mass
        ends.append(1-t2)
    return 1-mass,1/(len(trials)*price),ends


def main(base,folder):
    groups=read(base/'data'/'source.xlsx')
    with (base/'results'/'sensitivity.csv').open() as stream:
        expected={int(x['omit']):F(x['first_nonpositive_signed']) for x in csv.DictReader(stream)
                  if x['delay']==x['tol']=='3'}
    with (base/'results'/'trials.csv').open() as stream:
        full={int(x['trial']):x for x in csv.DictReader(stream)
              if x['test']=='e1370 25' and x['control']=='N2 25'}
    for t in (4,5,6):
        f=json.loads((folder/f'full-{t}.json').read_text())
        for name,field in (('positive','days'),('net','net')):
            val=single(groups[t,'e1370 25'],groups[t,'N2 25'],f[name],F(1),name=='positive')
            assert val==F(full[t][field])
    bad=0
    results={}
    for o in (0,4,5,6):
        cert=json.loads((folder/f'root-{o}.json').read_text())
        v,slope,ends=verify(groups,o,cert)
        assert v==expected[o]
        results[o]=[str(v),str(slope),list(map(str,ends))]
        for kind in ('edge','potential','value','mass','endpoint','dual','rowcol','offset','endrowcol'):
            failed=json.loads(json.dumps(cert))
            if kind=='edge':
                failed['witnesses'][0]['edges'][0][2]+=1
            if kind=='potential':
                failed['duals'][0]='1/123456'
            if kind=='endpoint':
                failed['endpoints']['right']['rho']=str(v)
            if kind=='dual':
                failed['endpoints']['left']['pairs'][0]['offset']='300'
            if kind=='rowcol':
                failed['witnesses'][0]['rowcol'][0]='1'
            if kind=='offset':
                failed['witnesses'][0]['offset']='-9999'
            if kind=='endrowcol':
                failed['endpoints']['left']['pairs'][0]['rowcol'][0]='1'
            if kind=='value':
                failed['optimum_sum']='-1/2'
            if kind=='mass':
                failed['retained']=str(1-v+F(1,100000))
                failed['omitted']=str(v-F(1,100000))
            try:
                verify(groups,o,failed)
            except AssertionError:
                bad+=1
            else:
                raise AssertionError((o,kind))
    print(json.dumps(dict(plans=33,roots_slopes_brackets=results,mutations_rejected=bad)))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
