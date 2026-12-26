"""Independent counts, shifted destinations, paired controls and corrupted prices."""
from fractions import Fraction as R
from math import comb, factorial, prod
from itertools import permutations
from pathlib import Path
from unittest.mock import patch
import gzip,json
import checkall66 as old
import verifysharp66 as V
import replaysharp66 as A
from checkrange66 import reject

def value(t):
    return R(prod(factorial(33-u) for u in t),factorial(33)*prod(factorial(u) for u in t))

def control():
    j=(10,11,12)
    f=R(66457573,26970)
    assert value(j)==f
    exceptions={(9,10,14):R(203,200),(9,11,13):R(201,200),(10,10,13):R(103,100)}
    cuts=set()
    for n in range(2,33):
        for k in range(1,n):
            key=tuple(sorted((k,n-k,33-n)))
            if key in exceptions:continue
            assert value(key)==R(comb(n,k)*comb(33-n+k,k),comb(33,k))
            cuts.add((n,k))
    assert len(cuts)==481
    for s,a in permutations(range(3),2):
        t=list(j)
        ratio=R(1)
        for q in (1,2,3):
            i,k=t[s],t[a]
            ratio*=R(i*(34-i),(k+1)*(33-k))
            t[s]-=1;t[a]+=1
            key=tuple(sorted(t))
            assert value(key)==f*ratio
            assert V.scale(j,s,a,q)==exceptions.get(key,1)
            if key!=j:assert A.endpoint_factor(t)==exceptions.get(key,1)
            if old.V.prefix_move(j,s,a,q):assert key not in exceptions
    for i,z in enumerate((R(103,100),R(1),R(1))):
        key=tuple(sorted((j[i],j[i],33-2*j[i])))
        assert V.factor(key)==exceptions.get(key,1)==z
    # Restore the unrestricted paired spectral cap and evaluate every block.
    with patch.object(old.V,'raw',V.raw),patch.object(old.V,'params',V.params):
        assert old.trial(19)==(955,6)
    print('ordered pairs, moves, self products, paired spectra',len(cuts),18,3,6)

def prices():
    w=old.V.source()[19][3]
    with gzip.open(Path(__file__).with_name('sharp66.json.gz')) as stream:
        data=json.load(stream)
    assert len(data)==21
    count=0
    for t,(den,idx,y) in enumerate(data):
        caps=[R(*p) for p in w]
        _,_,H,x,_,_=V.settings(19)
        rows=V.raw(19,caps,H,x,t)
        blocks=list(A.alternate(19,caps,t))
        with patch.object(V,'raw',return_value=rows),patch.object(A,'alternate',return_value=blocks):
            for fn in (V.verify,A.verify):
                fn(19,w,den,idx,y,t)
                for i in (0,5,6,7,137,173,174,175,176,527,-24,-23,-2,-1):
                    bad=list(y)
                    bad[i]+=1
                    count+=reject(fn,19,w,den,idx,bad,t)
                count+=reject(fn,19,w,0,idx,y,t)
                count+=reject(fn,19,w,den,idx[1:],y,t)
        for fn in (V.verify,A.verify):
            count+=reject(fn,19,w,den,idx,y,(t+1)%len(data))
    print('rejected altered records',count)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    control()
    prices()
