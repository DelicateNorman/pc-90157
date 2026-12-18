"""Boundary, high precision and certificate rejection checks for the finite comparison."""
from itertools import permutations
from math import prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from decimal import Decimal as D, localcontext
import gzip
import json
import verifyband410 as V
import replayband410 as A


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
    k,m,t,v,w,d,piv,Y=record
    n=0
    for i in range(4):
        bad=v[:]
        bad[i]=1
        n+=reject(V.parameters,k,m-4-k,bad,w)
        n+=reject(A.validate,k,m,bad,w)
    for i in range(6):
        bad=w[:]
        bad[i]=[100001,100000]
        n+=reject(V.parameters,k,m-4-k,v,bad)
        n+=reject(A.validate,k,m,v,bad)
    return n


def moves(k,m):
    j=(4,k,m-4-k)
    f=R(C(k+4,4)*C(m-k,4),C(m,4))
    steps=0
    for i,a,_ in permutations(range(3)):
        x,y,z=sorted(q+(a==v)-(i==v) for v,q in enumerate(j))
        valid=x==3 or (x==4 and (y==9 or y==11 and 48<=z<=118))
        assert valid==(i==0 or a==2 or i==2 and a==1 and 63<=m<=133)
        if valid:
            assert R(C(m-y,x)*C(m-z,x),C(m,x))/f==R(j[i]*(m-j[i]+1),(j[a]+1)*(m-j[a]))
            steps+=1
    return steps

def stress(record):
    k,m,t,v,w,d,piv,Y=record
    n=0
    tests=[record[:-1]+[Y[:-1]],record[:-2]+[piv[::-1],Y],
           record[:5]+[d+1,piv,Y], [k,m+1,t,v,w,d,piv,Y]]
    for i in (0,4,5,6,7,len(Y)-1):
        y=Y[:]
        y[i]+=1
        tests.append(record[:-1]+[y])
    for r in tests:
        n+=reject(V.check,r)
        n+=reject(A.replay,r)
    y=V.decode(record)
    caps=V.parameters(k,m-4-k,v,w)[0]
    _,sizes=V.system(k,m,t,caps)
    for i in (5,6,5+sizes.index(2),len(y)-1):
        z=y[:]
        z[i]=-z[i]
        n+=reject(V.pd,z,sizes)
    return n


def main():
    records=[]
    moves_used=bad=total=0
    small=1
    with gzip.open(Path(__file__).with_name('band410.jsonl.gz'),'rt') as f:
        for line in f:
            record=json.loads(line)
            records.append(record)
            k,m,t,v,w=record[:5]
            moves_used+=moves(k,m)
            bad+=perturb(record)
            with localcontext() as ctx:
                ctx.prec=80
                for g in gaps(k,m-4-k,v,w):
                    assert g>0
                    small=min(small,g)
                    total+=1
    pairs=[tuple(r[:2]) for r in records]
    assert len(pairs)==161
    V.coverage(pairs)
    for m in (51,62,63,76,77,133,134,211):
        i=pairs.index((10,m))
        bad+=reject(V.coverage,pairs[:i]+pairs[i+1:])
        bad+=stress(records[i])
    for m in (51,59,62):
        record=records[pairs.index((10,m))]
        # Change a multiplier in each order-eight removal block.
        for i in (103,124,142):
            y=record[-1][:]
            y[i]+=1
            bad+=reject(V.check,record[:-1]+[y])
            bad+=reject(A.replay,record[:-1]+[y])
    print(len(records),'records;',moves_used,'moves;',total,'decimal tests; minimum',small,
          ';',bad,'rejections')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
