"""Additional cap checks, coverage enumeration and invalid data controls."""
import gzip
import json
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import permutations
from math import comb as C,prod
from pathlib import Path
import verify231 as V
import replay231 as A


def gaps(k,l,u,w):
    m=k+l+3
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(3,k,l)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    yield sigma-x
    for i,q in enumerate(ks):
        eta=values[i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
        for j,Q in ((i,q),(i+3,m-q)):
            n=m-Q
            d=D(w[j][0])/w[j][1]
            L=(((Q+1)*n-m*(1-eta**2))/d).sqrt()
            assert 1<d<D((Q+1)*n)/m
            # Maximize both parabolas, including endpoints (no branch flags).
            x=min((Q*(1-d/(Q+1))).sqrt(),L*Q/(2*(Q+1)))
            y=min((n*(n-d)/(n-1)).sqrt(),L/2)
            yield d-min(1+L*x-(1+1/D(Q))*x*x,L*y-y*y+(n-d)/(n-1))


def boundaries():
    quadrants=list(enumerate((160,66,44,35,29,26,24,22,20,19,18,18),7))
    cases=set()
    holes={}
    for m in range(28,171):
        for i in range(7,(m-3)//2+1):
            j=m-3-i
            if any(i>=x and j>=y for x,y in quadrants):continue
            if A.admitted(3,j,i):cases.add((i,j))
            else:holes.setdefault(m,[]).append(i)
    assert sorted(cases)==list(V.targets())
    assert len(cases)==231 and sum(map(len,holes.values()))==64
    assert set(holes)==set(range(29,40))
    print('uncovered middle indices:',holes)
    assert max(3+i+j for i,j in cases)==169
    return sorted(cases)


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corruption')


def perturb(record):
    k,l,v,w,Y=record
    n=0
    # Invalid root, overlap, creation and removal caps.
    for i in range(4):
        bad=v[:]
        bad[i]=1
        n+=reject(V.parameters,k,l,bad,w)
    for i in range(6):
        bad=w[:]
        bad[i]=[100001,100000]
        n+=reject(V.parameters,k,l,v,bad)
    return n

def main():
    total=bad=0
    smallest=1
    cases=boundaries()
    with gzip.open(Path(__file__).with_name('six231.jsonl.gz'),'rt') as f:
        for pair,line in zip(cases,f,strict=True):
            record=json.loads(line)
            k,l,v,w,Y=record
            assert (k,l)==pair
            m=3+k+l
            f0=R(C(k+3,3)*C(l+3,3),C(m,3))
            for a,b,c in permutations([3,k,l]):
                assert R(C(m-c,a)*C(m-b,a),C(m,a))==f0
            with localcontext() as ctx:
                ctx.prec=80
                for g in gaps(k,l,v,w):
                    assert g>0
                    smallest=min(smallest,g)
                    total+=1
            bad+=perturb(record)
            if pair in [(7,18),(7,151),(8,28),(10,16),(12,13),(13,24)]:
                for h in (0,6,len(Y)//2,-1):
                    y=Y[:]
                    y[h]+=1
                    bad+=reject(V.check,[k,l,v,w,y])
                    bad+=reject(A.replay,k,l,w,y)
                bad+=reject(V.check,[k,l,v,w,Y[:-1]])
                y=Y[:]
                y[-1]=-1
                bad+=reject(V.check,[k,l,v,w,y])
                bad+=reject(A.replay,k,l,w,y)
    print(total,'strict decimal tests; minimum',smallest,';',bad,'rejections')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
