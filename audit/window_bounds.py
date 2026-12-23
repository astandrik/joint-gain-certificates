"""Outward bounds for Theorem 4A directly from Lemma 4B, without the renewal formula.

Each integer in a list represents the integral on one cell, in units of 1/S.
The input file is read only after all bounds have been computed.
"""
from fractions import Fraction as F
from pathlib import Path
import json

S=10**30


def half_cells(count,m,upper):
    window=0
    mass=[]
    for i in range(count):
        if upper:
            # On the cell, the preceding unit window is contained in the
            # previous m cells plus the cell itself. Move the latter left.
            a=(S+window+m-2)//(m-1)
            assert (m-1)*a>=S+window
        else:
            a=(S+window)//m
        mass.append(a)
        window+=a
        if i>=m-1:
            window-=mass[i-m+1]
    return mass


def certify_lower(cells,m):
    # k is constant inside each cell. Each sliding integral is affine there.
    prefix=[0]
    for a in cells:
        assert a>=0
        prefix.append(prefix[-1]+a)
    for i,a in enumerate(cells):
        for j in (i,i+1):
            assert m*a<=S+prefix[j]-prefix[max(0,j-m)]
            assert m*a<=S+prefix[min(len(cells),j+m)]-prefix[j]
    return prefix[-1]


def bracket(n,m):
    assert m>1 and m%2==0
    count=(n-1)*m//2
    up=2*sum(half_cells(count,m,True))
    half=half_cells(count,m,False)
    low=certify_lower(half+half[::-1],m)
    def value(x):
        return F((2*n+1)*S+x,(n+1)**2*S)
    assert low<=up
    return value(low),value(up)


def main():
    resolutions=[1024,16384]
    bounds={n:[bracket(n,m) for m in resolutions] for n in range(1,11)}
    # A too-large spike at the left boundary must be rejected.
    try:
        certify_lower([S//2+1,0],2)
    except AssertionError:
        pass
    else:
        raise AssertionError('invalid boundary density accepted')
    recorded=json.loads((Path(__file__).parent/'plateau.json').read_text())['endpoints']
    report={}
    for n,[(a,b),(lo,hi)] in bounds.items():
        target=F(recorded[str(n)]['floor_1e10_end'],10**10)
        assert a<=lo<=hi<=b and (n==1 or hi-lo<(b-a)/10)
        if n==1:
            assert target==lo==hi==F(3,4)
        else:
            assert lo<=target<target+F(1,10**10)<=hi
        # Print bounds rounded outwards, in millionths.
        p,q=lo*10**6,hi*10**6
        report[n]=[p.numerator//p.denominator,-(-q.numerator//q.denominator)]
    print(json.dumps(dict(cells_per_unit=resolutions,bounds_in_millionths=report,
                          invalid_density_rejected=True),sort_keys=True))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('enable assertions')
    main()
