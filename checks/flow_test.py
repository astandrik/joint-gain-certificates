from transport import curve, value
from fractions import Fraction as F
from itertools import permutations
from random import Random
from math import lcm
import json
rng=Random(123)
def verify():
 tests=0
 for n,p in [(2,2),(2,3),(3,2),(3,3),(4,4),(5,5)]:
    q=lcm(n,p)
    for _ in range(24):
        matrix=[[rng.randrange(-8,10) for i in range(p)] for _ in range(n)]
        partial=curve(matrix)
        sample=list(set(permutations([j%p for j in range(q)])))
        for cap in [None,-2,0,4]:
            choices=[sorted((matrix[i%n][j] if cap is None else min(cap,matrix[i%n][j])) for i,j in enumerate(z)) for z in sample]
            for k in range(q+1):
                assert value(partial,1-F(k,q),cap)==F(min(sum(z[:k]) for z in choices),q)
                tests+=1
 return tests
if __name__=='__main__':
 if not __debug__:
    raise RuntimeError('Enable assertions')
 print(json.dumps({'direct':verify()}))
