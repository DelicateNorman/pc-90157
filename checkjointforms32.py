"""Complement phases on finite determinants and algebraic boundary controls."""
from checksame32 import polarization
from checkkernel32 import divided
from checkshortpower32 import check
from shortpower32 import expand,KERNEL
from replayshortpower32 import COEF,expression
from jointprofile32 import test
from verifyjoint90 import tables,records
from replayjointprofile32 import profiles
from itertools import product
from math import prod
from fractions import Fraction as Q


def phases():
    # Whole pairs on the outside. The input includes the empty and full
    # sectors and the complement of each singleton pair.
    count=0
    for b in range(1,12):
        full=(1<<b)-1
        masks={0,full}
        masks.update(full^(1<<j) for j in range(b))
        z={m:(m-3,1+m%7) for m in masks}
        target=sum(x*x+y*y for x,y in z.values())
        value=0
        for signs in product((1,-1),repeat=b):
            w={k:prod(s for j,s in enumerate(signs) if k>>j&1) for k in z}
            value+=sum(sum(w[k]*pair[t] for k,pair in z.items())**2 for t in (0,1))
            count+=1
        assert value==target*2**b
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('polarization, divided powers, complementary signs',polarization(),divided(),phases())
    p=expand(KERNEL,45)
    assert p==expression(COEF,45)
    tests=[([i,45-i],[1,0]) for i in (1,2,3,22)]
    tests+=[([2,8,35],[6,-7,1]),([1,6,12,26],[14,5,-1,0]),
            ([5,7,9,24],[3,-5,11,2]),([2,3,8,9,23],[1,6,-11,8,2])]
    values=[check(45,g,x,p) for g,x in tests]
    print('contrasts, terms, tuples, nonzero second levels',len(tests),len(p),*map(sum,zip(*values)))
    row=next(r for r in records() if r[0]==183)
    g,h=Q(row[0],1000),row[1]
    d=Q(21600-h-70,2025)
    for f in (lambda:profiles(d,g),lambda:test(d,g,*tables())):
        try:f()
        except AssertionError:pass
        else:raise AssertionError('unexpected stronger profile')
    print('rejected stronger profiles',2)
