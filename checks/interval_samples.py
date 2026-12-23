"""Additional numerical LP check of the scalar projection, with partial retained masses."""
from fractions import Fraction as F
from random import Random
from collections import Counter
import json
import numpy as np
from direct_lp import primal
from intervals import price_projection

def test():
    rng=Random(91223)
    fractions=[F(1),F(3,4),F(2,3),F(1,3),F(1,4),F(1,10)]
    tally=Counter()
    for i in range(100):
        n=rng.randint(1,7)
        p=rng.randint(1,7)
        x=[tuple(rng.randrange(2,10) for j in range(2)) for _ in range(n)]
        y=[tuple(rng.randrange(0,6) for j in range(2)) for _ in range(p)]
        matrix=np.array([[max(0,min(a-c,b-d)) for c,d in y] for a,b in x])
        for mass in fractions:
            optimum,plan=primal(matrix,mass)
            _,count,checks=price_projection(x,y,plan,mass)
            if optimum>0:
                assert checks and checks[-1]==optimum
                tally['positive']+=1
            else:
                tally['zero']+=1
            tally['intervals']+=count
    print(json.dumps(tally,sort_keys=True))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    test()
