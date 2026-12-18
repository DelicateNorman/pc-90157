"""Boundary, occupation, interval and negative checks."""
from math import comb as C, prod
from functools import cache
from pathlib import Path
from fractions import Fraction as R
import gzip
import json
import verifymiddle66 as V
import replaymiddle66 as A


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('a modification survived')


def paired(m,rows):
    @cache
    def weight(q,h,t):
        p=h-2*t
        if q<p+t or m-q<t:return R(0)
        return R(C(m-p,q-p-t)*C(m-q+t,t)**2,C(m-p,t)*C(m,q))
    def trace(j,k,h):
        ans=0
        for t in range(h//2+1):
            p=h-2*t
            dim=C(2*m,p)-(C(2*m,p-2) if p>=2 else 0)
            ans+=dim*weight(j,h,t)*weight(k,h,t)
        return ans
    q=[6,6,m-12]
    def level(i,t):
        return R(6,m) if i==4 else weight(q[i-1],2,t)
    vals={():1}
    for key in set().union(*rows)-{()}:
        if len(key)==4:
            vals[key]=sum(dim*prod(level(i,t) for i in key[1:])
                          for t,dim in enumerate((C(2*m,2)-1,1)))
            continue
        i,j,h=key
        vals[key]=trace(q[i],q[j],h)
        for u in (q[i],q[j]):
            assert sum((C(2*m,h-2*t)-(C(2*m,h-2*t-2) if h>2*t+1 else 0))*weight(u,h,t)
                       for t in range(h//2+1))==C(2*u,h)
    assert all(sum(R(int(v.a(m)),int(v.b(m)))*vals[k] for k,v in row.items())==0 for row in rows)


def spectral(m,x):
    c=R(12*(m-11),m)
    a=1
    b=0
    p=R(1)
    for t in range(2,13):
        a+=p
        b+=p*R(24-2*t,t)
        p*=R(t*(m-11+t)-2*(t+1),t*(m-11+t))
    for s in range(2,int(276/x)+1):
        assert a+(b+22-R(22,s))*(1/(4*(c-1))+(s-1)/(4*(x-1)))<c+(s-1)*x


def bounds():
    m=30000
    f=R(924*C(m-6,6),C(m,6))
    L=R(C(2*m,12),C(2*m-12,12))*f/924
    assert R(1001200,1000000)<L<R(1001201,1000000)
    for n in range(2*m+1,2*m+201):
        f*=R((n-12)**2,n*(n-24))
        if n%2==0:
            j=n//2
            H=prod(R(n-i,n-12-i) for i in range(1,12,2))
            assert f==L*R(924*C(j-6,6),C(j,6))/H

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    bounds()
    for m in range(28,651):spectral(m,R(43 if m<49 else 41,10))
    spectral(49,R(43,10))
    with gzip.open(Path(__file__).with_name('middle66.json.gz'),'rt') as f:data=json.load(f)
    bad=0
    for a,b,y in data:
        edge=43 if a==28 else 41
        r,sizes=V.system(V.K(edge,10))
        x=A.R(edge,10)
        for m in (a,(a+b)//2,b):
            paired(m,r)
            weights=[A.value(p,m) for p in y]
            A.replay(m,x,weights)
            bad+=reject(A.replay,m,x+A.R(1,10),weights)
            for j in (0,2,3,4,10,11,22,24,25,28,33,37,69,115):
                alt=weights[:]
                alt[j]+=1
                bad+=reject(A.replay,m,x,alt)
        for j in (3,5,10,24,115):
            v=[V.P(p) for p in y]
            v[j]=-v[j]
            bad+=reject(V.signs,v,sizes,a,b)
            bad+=reject(A.test_signs,1,[int(v[j](a))])
        print(a,b,bad,'rejections')
    print('21 paired and endpoint/interior checks; 624 spectral tests; 200 projection steps')
