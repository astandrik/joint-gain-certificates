"""Independent endpoint and lower-tail/upper-tail audit of signed trimming."""
import csv, json, sys, hashlib, zipfile
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from xml.etree import ElementTree as ET


def getdata(source):
    assert hashlib.sha256(source.read_bytes()).hexdigest()=='6d3855d74fc17f9103b75a19ffd691fb5e41b13a6ea8809bed27b57c5b2b80fa'
    with zipfile.ZipFile(source) as f:
        root=ET.fromstring(f.read('xl/worksheets/sheet1.xml'))
        strings=[''.join(s.itertext()) for s in ET.fromstring(f.read('xl/sharedStrings.xml'))]
    data=defaultdict(list)
    for row in root.findall('.//{*}row')[1:]:
        cols=row.findall('{*}c')
        if cols[0].findtext('{*}v') not in ['4','5','6']:
            continue
        assert [v.attrib['r'][0] for v in cols[:6]]==list('ABCDEF')
        t,label,l,freq,c,h=[x.findtext('{*}v') for x in cols[:6]]
        assert freq=='1'
        data[int(t),strings[int(label)]].append(tuple(map(int,(l,c,h))))
    return data


def selectors(rows,x,g,e):
    pts=[]
    for l,c,h in rows:
        if x:
            pts.append((max(l-g,0,h-e if c==0 else 0),max(0,h-e) if c==0 else 0))
        else:
            pts.append((l,min(l,h+e)) if not c else (120,120))
    return pts


def tails(data,test,control,trial,g,e):
    x=selectors(data[trial,test],True,g,e)
    y=selectors(data[trial,control],False,g,e)
    grid=sorted({a-b for group in (x,y) for a,_ in group for _,b in group})
    def ordered(z):
        return sorted(min(l-z,h) for l,h in x),sorted((max(l-z,h) for l,h in y),reverse=True)
    return [(z,*ordered(z)) for z in grid]


def numerator(a,k,den):
    whole,ticks=divmod(k*len(a),den)
    return (sum(a[:whole])*den+(a[whole]*ticks if ticks else 0))


def exact(grid,r):
    den=r.denominator
    k=den-r.numerator
    n=len(grid[0][1])
    m=len(grid[0][2])
    def item(z,a,b):
        return (numerator(a,k,den)*m-numerator(b,k,den)*n,z)
    # Each piecewise-linear concave objective attains a maximum on this finite grid.
    score,z=max(item(*row) for row in grid)
    return F(score,n*m*den),z


def check(source,results):
    data=getdata(source)
    def read(name):
        with (results/(name+'.csv')).open() as stream:
            return list(csv.DictReader(stream))
    grids={}
    def make(test,control,g=3,e=3):
        k=(test,control,g,e)
        if k not in grids:
            grids[k]=[tails(data,test,control,i,g,e) for i in (4,5,6)]
        return grids[k]
    def total(g,r,omit=0):
        z=[exact(row,r) for i,row in enumerate(g,4) if i!=omit]
        return sum(v for v,_ in z)/len(z),[w for _,w in z]
    def check_zero(g,rate,omit=0):
        v,z=total(g,rate,omit)
        if rate==0:
            assert v<=0
        else:
            assert v==0 and total(g,rate-F(1,10**7),omit)[0]>0
            if rate<1:
                assert total(g,rate+F(1,10**7),omit)[0]<0
        return z
    for row in read('summary'):
        gr=make(row['test'],row['control'])
        assert total(gr,F(0))[0]==F(row['net'])
        check_zero(gr,F(row['first_nonpositive_signed']))
    report=[]
    for row in read('sensitivity'):
        g,e,omit=[int(row[k]) for k in ['delay','tol','omit']]
        gr=make('e1370 25','N2 25',g,e)
        assert total(gr,F(0),omit)[0]==F(row['net'])
        z=check_zero(gr,F(row['first_nonpositive_signed']),omit)
        report.append([g,e,omit,row['first_nonpositive_signed'],z])
    for row in read('trimming'):
        gr=make('e1370 25','N2 25')
        for i,trial in enumerate(gr,4):
            assert exact(trial,F(row['rho']))[0]==F(row[f'n{i}'])
    print(json.dumps(dict(contrasts=len(read('summary')),checks=report,trial_rates=3*len(read('trimming')))))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    check(Path(sys.argv[1]),Path(sys.argv[2]))
