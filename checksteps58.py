"""Boundary, high precision and certificate rejection checks for ten out of 24."""
from itertools import combinations, permutations
from math import prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from decimal import Decimal as D, localcontext
import gzip
import json
import verifysteps58 as V
import replaysteps58 as A


def gaps(k,l,u,w):
    m=k+l+5
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(5,k,l)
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
    _,m,e,v,w,d,piv,Y=record
    n=0
    for i in range(4):
        bad=v[:]
        bad[i]=1
        n+=reject(V.parameters,8,m-13,bad,w)
        n+=reject(A.validate,m,bad,w)
    for i in range(6):
        bad=w[:]
        bad[i]=[100001,100000]
        n+=reject(V.parameters,8,m-13,v,bad)
        n+=reject(A.validate,m,v,bad)
    return n


def exterior():
    def norm(a):return int(sum((v.conjugate()*v).real for v in a.values()))
    def product(a,b):
        out={}
        for s,x in a.items():
            for t,y in b.items():
                if s&t:continue
                sign=(-1)**sum(i>j for i in s for j in t)
                out[s|t]=out.get(s|t,0)+sign*x*y
        return out
    for m in (13,14,15):
        def pair(k):
            return {frozenset(2*i+t for i in S for t in range(2)):(1,1j,-1,-1j)[sum(S)%4]
                    for S in combinations(range(m),k)}
        X,Y=pair(5),pair(8)
        Z=product(X,Y)
        assert Z=={k:1287*v for k,v in pair(13).items()}
        assert R(norm(Z),norm(X)*norm(Y))==R(1287*C(m-8,5),C(m,5))

def moves(m):
    j=[5,8,m-13]
    cnt=0
    f=R(1287*C(m-8,5),C(m,5))
    for i,a,_ in permutations(range(3)):
        x,y,z=sorted(t+(u==a)-(u==i) for u,t in enumerate(j))
        if x==4 and 6<=y<=9 or (x,y)==(5,7):
            assert i==0 or a==2
            r=R(C(x+y,x)*C(x+z,x),C(m,x))/f
            assert r==R(j[i]*(m-j[i]+1),(j[a]+1)*(m-j[a]))
            cnt+=1
        else:assert i!=0 and a!=2
    assert cnt==3
    return cnt

def stress(r):
    h,m,e,v,w,d,p,Y=r
    n=0
    tests=[r[:-1]+[Y[:-1]],r[:-2]+[p[::-1],Y],r[:5]+[d+1,p,Y]]
    for i in (0,3,5,6,7,39,len(Y)-1):
        z=Y[:]
        z[i]+=1
        tests.append(r[:-1]+[z])
    for edge in (20,40,46):
        tests.append(r[:2]+[edge]+r[3:])
    for test in tests:
        n+=reject(V.check,test)
        n+=reject(A.replay,test)
    caps=V.parameters(8,m-13,v,w)[0]
    rows,sizes=V.system(m,R(e,10),caps)
    for a in [5,6,5+sizes.index(2),len(Y)-1]:
        z=V.decode(r)
        z[a]=-z[a]
        n+=reject(V.pd,z,sizes)
    # A weaker spectral bound on its own cannot replace the stored one.
    n+=reject(A.replay,r[:2]+[e+2]+r[3:])
    return n


def commutator():
    # Integer real and imaginary parts. Each test mode has squared norm four.
    def ip(a,b):return sum(x.conjugate()*b.get(k,0) for k,x in a.items())
    def norm(a):return ip(a,a).real
    def term(out,k,x):out[k]=out.get(k,0)+x
    def sign(i,j):return (-1)**sum(a>b for a in i for b in j)
    def drop(v,A):
        out={}
        for k,x in A.items():
            for p,y in v.items():
                if p<=k:term(out,k-p,sign(p,k-p)*y.conjugate()*x)
        return out
    def one_body(v):
        for p,z in v.items():
            a,b=sorted(p)
            yield a,b,z
            yield b,a,-z
    def cross(v,w,Y,Z):
        # <Y, Gamma(G_v G_w^*) Z>
        ans=0
        for a,b,x in one_body(v):
            for c,d,y in one_body(w):
                if b==d:
                    ans+=x*y.conjugate()*ip(drop({frozenset([a]):1},Y),drop({frozenset([c]):1},Z))
        return ans
    modes=[{frozenset(p):1j**(i*k) for k,p in enumerate([(0,1),(1,2),(2,3),(0,4)])} for i in range(3)]
    for n in (24,26):
        X={frozenset(range(n+4))-frozenset(j):((1j)**i)*(1+i%5)
           for i,j in enumerate(combinations(range(8),4))}
        Y=[drop(v,X) for v in modes]
        H={}
        for v,y in zip(modes,Y):
            for p,x in v.items():
                for k,z in y.items():
                    if not p&k:term(H,p|k,x*z*sign(p,k))
        t1=sum(norm(y) for y in Y)
        t2=sum(norm(drop(v,y)) for v in modes for y in Y)
        d=sum(cross(v,w,y,z) for v,z in zip(modes,Y) for w,y in zip(modes,Y))
        wrong=sum(cross(w,v,y,z) for v,z in zip(modes,Y) for w,y in zip(modes,Y))
        assert d!=wrong and norm(H)==4*t1+t2-d
        assert ip(X,H)==t1 and t1**2<=norm(X)*norm(H)
        assert all(cross(v,v,y,y).real>=0 for v,y in zip(modes,Y))


def main():
    commutator()
    exterior()
    count=bad=total=0
    least=1
    prev=None
    with gzip.open(Path(__file__).with_name('steps58.jsonl.gz'),'rt') as f:
        for m,line in zip(range(28,400),f,strict=True):
            r=json.loads(line)
            assert m==r[1]
            if m in (28,79,80,150,300,399) or r[2]!=prev:bad+=stress(r)
            if r[2]!=prev:print('threshold',r[2],'from',m)
            prev=r[2]
            count+=moves(m)
            bad+=perturb(r)
            with localcontext() as ctx:
                ctx.prec=80
                for t in gaps(8,m-13,*r[3:5]):
                    assert t>0
                    total+=1
                    least=min(least,t)
    print(count,'moves;',total,'decimal tests; minimum',least)
    print(bad,'rejections; paired 13..15; complex commutator at 24 and 26 particles')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
