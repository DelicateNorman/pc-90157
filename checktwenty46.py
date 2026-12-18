"""Boundary, high precision and certificate rejection checks for twenty fermions."""
from itertools import combinations
from math import prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from decimal import Decimal as D, localcontext
import gzip
import json
import verifytwenty46 as V
import replaytwenty46 as A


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
    m,e,v,w,d,piv,Y=record
    n=0
    for i in range(4):
        bad=v[:]
        bad[i]=1
        n+=reject(V.parameters,6,m-10,bad,w)
        n+=reject(A.validate,m,bad,w)
    for i in range(6):
        bad=w[:]
        bad[i]=[100001,100000]
        n+=reject(V.parameters,6,m-10,v,bad)
        n+=reject(A.validate,m,v,bad)
    return n


def stress(record):
    m,e,v,w,d,piv,Y=record
    n=0
    tests=[record[:-1]+[Y[:-1]],record[:-2]+[piv[1:]+[piv[0]],Y],
           record[:4]+[d+1,piv,Y], [m+1,e,v,w,d,piv,Y]]
    if e:tests.append([m,e+1,v,w,d,piv,Y])
    for i in (0,3,5,6,7,35,37,56,68,69,104,574):
        y=Y[:]
        y[i]+=1
        tests.append(record[:-1]+[y])
    for r in tests:
        n+=reject(V.check,r)
        n+=reject(A.replay,r)
    y=V.decode(record)
    caps=V.parameters(6,m-10,v,w)[0] if not e else [R(1)]*6
    _,sizes=V.system(m,e,caps)
    for i in (5,6,35,574):
        z=y[:]
        z[i]=-z[i]
        n+=reject(V.pd,z,sizes)
    return n


def moves(m):
    j=(4,6,m-10)
    targets=[]
    for s in (0,1):
        for a in range(3):
            if s==a:continue
            x,y,z=sorted(q+(i==a)-(i==s) for i,q in enumerate(j))
            assert z==m-x-y
            targets.append((x,y))
            # Ratio after moving one pair, from factorial recursion.
            ratio=R(j[s]*(m-j[s]+1),(j[a]+1)*(m-j[a]))
            trial=R(210*C(m-6,4),C(m,4))
            assert ratio*trial==R(C(x+y,x)*C(x+z,x),C(m,x))
    assert sorted(targets)==[(3,6),(3,7),(4,5),(5,5)]
    return len(targets)
def exterior():
    def norm(a):return int(sum((v.conjugate()*v).real for v in a.values()))
    def project(a,i):return {k:v for k,v in a.items() if i not in k}
    def product(a,b):
        out={}
        for s,x in a.items():
            for t,y in b.items():
                if s&t:continue
                sign=(-1)**sum(i>j for i in s for j in t)
                out[s|t]=out.get(s|t,0)+sign*x*y
        return out
    for n in (21,22,23,24):
        X={frozenset((i+j)%n for i in (0,1,3,4,8,9,11,12)):1j**j for j in range(n)}
        Y={frozenset((i+j)%n for i in (2,5,6,7,10,13,14,15,16,17,18,19)):j-2j for j in range(5)}
        Z=product(X,Y)
        assert norm(Z)>0
        lhs=rhs=0
        for i in range(n):
            a,b=project(X,i),project(Y,i)
            assert n*norm(a)==(n-8)*norm(X)
            assert product(a,b)==project(Z,i)
            lhs+=norm(product(a,b))
            rhs+=norm(a)*norm(b)
        assert lhs==(n-20)*norm(Z)
        assert n*rhs==(n-8)*(n-12)*norm(X)*norm(Y)
    for m in (10,11,12):
        def pair(k):
            return {frozenset(2*i+t for i in S for t in range(2)):1j**sum(S)
                    for S in combinations(range(m),k)}
        X,Y=pair(4),pair(6)
        Z=product(X,Y)
        assert Z=={k:210*v for k,v in pair(10).items()}
        assert R(norm(Z),norm(X)*norm(Y))==R(210*C(m-6,4),C(m,4))

def main():
    exterior()
    records=[]
    moves_used=bad=total=0
    small=1
    with gzip.open(Path(__file__).with_name('twenty46.jsonl.gz'),'rt') as f:
        for line in f:
            record=json.loads(line)
            records.append(record)
            m,e,v,w=record[:4]
            moves_used+=moves(m)
            if e:continue
            bad+=perturb(record)
            with localcontext() as ctx:
                ctx.prec=80
                for g in gaps(6,m-10,v,w):
                    assert g>0
                    small=min(small,g)
                    total+=1
    for i in (0,349,699,700,-1):bad+=stress(records[i])
    pairs=[tuple(r[:2]) for r in records]
    assert len(pairs)==709
    for i in [0,399,699,*range(700,709)]:
        for test in V.coverage,A.cover:
            bad+=reject(test,pairs[:i]+pairs[i+1:])
    for i in range(700,709):
        m,e=pairs[i]
        # The last step from the preceding anchor is tight to one integer.
        for test in V.coverage,A.cover:
            bad+=reject(test,pairs[:i]+[(m+1,e)]+pairs[i+1:])
    for test in V.coverage,A.cover:
        bad+=reject(test,pairs[:-1]+[(20568,730)])
    print(len(records),'records;',moves_used,'moves;',total,'decimal tests; minimum',small,
          ';',bad,'rejections; orbitals 21..24; paired 10..12')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
