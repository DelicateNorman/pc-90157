"""Rational checks of the Gram scaling and rejection of changed endpoints."""
from fractions import Fraction as Q
from math import prod,factorial
from random import Random
from unittest.mock import patch
from checkrange66 import reject
import verifyall66 as V,replayall66 as W
if not __debug__:raise RuntimeError('enable assertions')

def val(t):
    return Q(prod(factorial(33-i)for i in t),factorial(33)*prod(factorial(i)for i in t))

rng=Random(6619)
count=0
for t in V.triples:
    for _ in range(100):
        base=val(t)
        endpoint=base*V.factor(t)
        actual=endpoint*(1+Q(rng.randint(0,1000),1000))
        v=[rng.randrange(1,500) for _ in range(2)]
        d=rng.randint(1,2000)
        z=[Q(rng.randint(-100,100),rng.randint(1,50)) for _ in range(2)]
        A=[[rng.randint(-1000,1000) for _ in range(4)]for _ in range(2)]
        s=sum(z[i]*v[i]for i in range(2))**2/d
        sq=sum(sum(b*c for b,c in zip(col,z))**2 for col in zip(*A))
        G=actual*s+sq
        assert (G-(actual-endpoint)*s)/endpoint-G/actual==(1/endpoint-1/actual)*sq>=0
        if V.factor(t)>1:
            assert actual>=base*(Q(41,40)if t==(10,10,13) else Q(1))
        count+=1
print('Gram scaling checks',count)
bad=0
raw=V.factor
for i,(_,_,_,w,recs)in enumerate(V.source()):
 t=V.triples[i]
 if raw(t)==1:continue
 for case in (0,len(recs)-1):
    with patch.object(V,'factor',lambda a:raw(a)+Q(tuple(sorted(a))==t,1000000)):
        bad+=reject(V.verify,i,w,*recs[case],case)
    with patch.object(W,'endpoint_factor',lambda a:raw(a)+Q(tuple(sorted(a))==t,1000000)):
        bad+=reject(W.verify,i,w,*recs[case],case)
print('rejected modified endpoint coefficients',bad)
assert bad==16
