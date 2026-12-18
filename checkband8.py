"""Boundary, high precision and certificate rejection checks for the band."""
from itertools import permutations
from math import prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from decimal import Decimal as D, localcontext
import gzip
import json
import verifyband8 as V
import replayband8 as A


def gaps(k,l,u,w):
    m=k+l+4
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(4,k,l)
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


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corruption')


def perturb(record):
    k,l,v,w,h,Y=record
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
    cases=set(V.targets())
    seen=set()
    moves=0
    for m in range(6,51):
        for k in range(1,m-4):
            l=m-k-4
            p=tuple(sorted((k,l)))
            if k==l or m<=27 or min(k,l)<=5:
                assert p not in cases
            else:
                assert p in cases
                seen.add(p)
    assert cases==seen and len(seen)==270
    bad=total=ne=0
    small=1
    stress={(6,18),(11,13),(8,23),(15,16),(20,21),(6,40),(22,24)}
    assert stress<=cases
    with gzip.open(Path(__file__).with_name('band8.jsonl.gz'),'rt') as f:
        for pair,line in zip(V.targets(),f,strict=True):
            record=json.loads(line)
            k,l,v,w,h,Y=record
            m=k+l+4
            assert (k,l)==pair
            f0=R(C(k+4,4)*C(l+4,4),C(m,4))
            for a,b,c in permutations([4,k,l]):
                assert R(C(m-c,a)*C(m-b,a),C(m,a))==f0
                for d in (1,2,3,4):
                    parts=sorted((a-d,b+d,c))
                    assert min(parts)>=0
                    if parts[0]==4:
                        x,y=parts[1:]
                        assert x<=5 or x==y or (x,y) in cases
                    if parts[0]<=4:moves+=1
            with localcontext() as ctx:
                ctx.prec=80
                for g in gaps(k,l,v,w):
                    assert g>0
                    small=min(small,g)
                    total+=1
            bad+=perturb(record)
            for i,q in enumerate(pair):
                cap=R(*w[4+i])
                t=cap*h[i]/100
                ne+=int(C(2*q,2)/t)-1
                bad+=reject(V.check_edge,q,m,cap,25)
            if pair in stress:
                caps,_=V.parameters(k,l,v,w)
                _,sizes=V.system(k,l,caps,h)
                last=5+sizes.index(2)
                for index in (5,7,last-2,last-1,len(Y)-1):
                    y=Y[:]
                    y[index]+=1
                    bad+=reject(V.check,[k,l,v,w,h,y])
                    bad+=reject(A.replay,k,l,w,h,y)
                bad+=reject(V.check,[k,l,v,w,h,Y[:-1]])
                bad+=reject(A.replay,k,l,w,h,Y+[1])
                bad+=reject(V.check,[k,l,v,w,[h[0]+1,h[1]],Y])
                bad+=reject(A.replay,k,l,w,[h[0]+1,h[1]],Y)
    print(len(cases),'pairs;',moves,'admissible moves;',ne,'excess counts;',
          total,'decimal tests; minimum',small,';',bad,'rejections')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
