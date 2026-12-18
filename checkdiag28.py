"""Boundary, high precision and certificate rejection checks for the equal split of 28."""
from itertools import combinations, permutations
from math import prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from decimal import Decimal as D, localcontext
import gzip
import json
import verifydiag28 as V
import verifytwelve28 as B
import replaydiag28 as A


def gaps(k,l,u,w):
    m=k+l+7
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(7,k,l)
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
        n+=reject(V.parameters,7,m-14,bad,w)
        n+=reject(A.validate,m,bad,w)
    for i in range(6):
        bad=w[:]
        bad[i]=[100001,100000]
        n+=reject(V.parameters,7,m-14,v,bad)
        n+=reject(A.validate,m,v,bad)
    return n


def trial(m,q,h,edge,diag):
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    mod=V if diag else B
    rows,sizes=mod.system(m,R(edge,10),caps,h)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=4 if diag else 5
    assert res[:off+2]==[0]*(off+1)+[1]
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=res[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            p=M[i][i]
            assert p>=0
            if not p:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/p
    assert off==len(rows)
    return len(rows)


def cube():
    # Gaussian integers; inputs in 56 orbitals with and without a nonzero cube.
    def sign(a,b):return (-1)**sum(i>j for i in a for j in b)
    def wedge(X,Y):
        D={}
        for a,x in X.items():
            for b,y in Y.items():
                if a&b:continue
                D[a|b]=D.get(a|b,0)+sign(a,b)*x*y
        return D
    def partial(X,i):
        return {a-{i}:x*sign({i},a-{i}) for a,x in X.items() if i in a}
    def norm(X):return sum((x.conjugate()*x).real for x in X.values())
    def drop(X,Y):
        Z={}
        for a,x in X.items():
            for b,y in Y.items():
                if a<=b:
                    t=b-a
                    Z[t]=Z.get(t,0)+sign(a,t)*x.conjugate()*y
        return Z
    def star(X):
        b=frozenset(range(56))
        return {b-a:x.conjugate()*sign(a,b-a) for a,x in X.items()}
    for d in (2,3,4):
        X={frozenset(range(14*i,14*i+14)):x for i,x in enumerate([1,1j,1-2j,2+1j][:d])}
        X[frozenset(range(1,15))]=2-1j
        X[frozenset(range(0,28,2))]=-1j
        P=wedge(X,X)
        Y=star(P)
        t=norm(drop(X,Y))
        assert t==norm(wedge(P,X)) and bool(t)==(d>2)
        s=sum(norm(drop(partial(X,i),Y)) for i in range(56))
        assert 3*s==14*t
        if t:assert 3*s!=13*t and 3*s!=15*t


def stress(r):
    m,e,v,w,d,p,Y=r
    tests=[r[:-1]+[Y[:-1]],r[:-2]+[p[::-1],Y],r[:4]+[d+1,p,Y]]
    for i in (0,3,4,5,6,13,28,50,64,65,78,79,86,87,127,150,220,305):
        z=Y[:]
        z[i]+=1
        tests.append(r[:-1]+[z])
    for edge in (20,40,e+1):
        tests.append([m,edge]+r[2:])
    n=0
    for test in tests:
        n+=reject(V.check,test)
        n+=reject(A.replay,test)
    y=V.decode(r)
    caps=V.parameters(7,m-14,v,w)[0]
    _,sizes=V.system(m,R(e,10),caps,6)
    for a in [4,5,4+sizes.index(2),len(y)-1]:
        z=y[:]
        z[a]=-z[a]
        n+=reject(V.pd,z,sizes)
    return n


def main():
    cube()
    tested=bad=trial_rows=0
    least=1
    points=[]
    samples=[28,29,39,40,75,120,176]
    with gzip.open(Path(__file__).with_name('diag28.jsonl.gz'),'rt') as f:
        for line in f:
            r=json.loads(line)
            m,e,v,w=r[:4]
            points.append(m)
            if m in samples:
                bad+=stress(r)
                trial_rows+=trial(m,[7,7,m-14],6,e,True)
            bad+=perturb(r)
            with localcontext() as ctx:
                ctx.prec=80
                for t in gaps(7,m-14,v,w):
                    assert t>0
                    tested+=1
                    least=min(least,t)
    with gzip.open(Path(__file__).with_name('twelve28.jsonl.gz'),'rt') as f:
        for line in f:
            h,m,e=json.loads(line)[:3]
            if m in samples:trial_rows+=trial(m,[6,8,m-14],h,e,False)
    for fn in (V.coverage,A.cover):
        fn(points)
        for i in (0,11,12,90,148):
            bad+=reject(fn,points[:i]+points[i+1:])
            bad+=reject(fn,points[:i]+[points[i]-1]+points[i+1:])
    print('paired entries',trial_rows,'decimal tests',tested,'least',least)
    print('complex cubic tests 3; altered inputs rejected',bad)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
