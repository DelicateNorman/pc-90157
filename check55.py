"""Ancillary checks of cap extrema, direct complex identities and corruptions."""
from decimal import Decimal as D,localcontext
from fractions import Fraction as R
from itertools import permutations
from math import comb as C,prod
from pathlib import Path
from random import Random
import gzip
import json

from integer import adjoint,norm,inner,wedge
from split import matrix,mm,star,lin
import verify55 as V
import replay55 as A


def gaps(m,v,w):
    sig,x,y=[D(z)/10**6 for z in v]
    q=(5,5,m-10)
    u=[D(z)/(m-z) for z in q]
    p=[D(C(z,2))/C(m-z,2) for z in q]
    yield sig-(1+(1-8*prod(u)).sqrt())/2
    a,b=sum(z*p[i-1] for i,z in enumerate(p)),2*prod(p)
    t=1+a+b
    for _ in range(40):t-=(t**3-a*t-b)/(3*t*t-a)
    assert t>0 and abs(t**3-a*t-b)<D('1e-68')
    yield sig-t
    for i,e in [(0,x),(2,y)]:
        z=(u[i-1]*u[i-2]).sqrt()
        yield e+2*((e-z)/(1-z)).sqrt()-3*sig/(2-sig)
    for (j,e),(a,b) in zip([(5,x),(m-10,y),(m-5,x),(10,y)],w,strict=True):
        d=D(a)/b
        n=m-j
        L=(((j+1)*n-m*(1-e*e))/d).sqrt()
        assert 1<d<D((j+1)*n)/m
        r=min((j*(1-d/(j+1))).sqrt(),L*j/(2*(j+1)))
        s=min((n*(n-d)/(n-1)).sqrt(),L/2)
        yield d-min(1+L*r-(1+1/D(j))*r*r,L*s-s*s+(n-d)/(n-1))


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('corruption accepted')

def direct(seed):
    m=16
    rng=Random(seed)
    def sample(b):
        w={sum(1<<s for s in rng.sample(range(2*m),b)):
           (rng.randint(1,9),rng.randint(-7,6)) for _ in range(8)}
        w[(1<<b)-1]=(2,-3)
        w[((1<<b)-1)<<(2*m-b)]=(-1,5)
        return w
    X,Y=sample(10),sample(12)
    Z=sample(10)
    assert norm(wedge(X,X))
    assert lin((1,wedge(lin((1,X),(1,Z)),lin((1,X),(1,Z)))),
               (-1,wedge(lin((1,X),(-1,Z)),lin((1,X),(-1,Z)))))==lin((4,wedge(X,Z)))
    for V,b in [(X,10),(Y,12)]:
        t=[norm(mm(star(matrix(X,h)),matrix(V,h))) for h in range(11)]
        assert norm(wedge(X,V))==sum((-1)**h*x for h,x in enumerate(t))
        assert norm(adjoint(X,V))==t[-1]
        for h in [2,4]:
            a=d=z=im=0
            allowed={J for B in (X,V) for J,K in matrix(B,h)}
            for J in allowed:
                g={sum(1<<v for v in J):(1,0)}
                s=wedge(adjoint(g,X),V)
                q=wedge(X,adjoint(g,V))
                a+=norm(s)
                d+=norm(q)
                u,v=inner(s,q)
                z+=u;im+=v
            assert a==sum((-1)**i*C(10-i,h)*x for i,x in enumerate(t))
            assert d==sum((-1)**i*C(b-i,h)*x for i,x in enumerate(t))
            assert not im and z==sum((-1)**i*C(i,h)*x for i,x in enumerate(t))
            assert z!=0
    print('self and mixed removal checks',seed)

def paired(m):
    def weight(q,h,t):
        p=h-2*t
        if q<p+t or m-q<t:return R()
        return R(C(m-p,q-p-t)*C(m-q+t,t)**2,C(m-p,t)*C(m,q))
    def trace(j,k,h):
        ans=0
        for t in range(h//2+1):
            p=h-2*t
            dim=C(2*m,p)-(C(2*m,p-2) if p>=2 else 0)
            ans+=dim*weight(j,h,t)*weight(k,h,t)
        return ans
    q=[5,5,m-10]
    rows,_,_=V.system(m,R)
    allcols=set().union(*rows)
    vals={():1}
    for i,j,h in sorted(allcols-{()}):
        vals[i,j,h]=trace(q[i],q[j],h)
        for u in (q[i],q[j]):
            assert sum((C(2*m,h-2*t)-(C(2*m,h-2*t-2) if h>2*t+1 else 0))*weight(u,h,t)
                       for t in range(h//2+1))==C(2*u,h)
    assert all(sum(z*vals[k] for k,z in row.items())==0 for row in rows)
    print('paired spectral contact',m,len(rows))


def controls():
    bad=count=0
    low=D(1)
    with gzip.open(Path(__file__).with_name('mids55.jsonl.gz'),'rt') as f:
        for m,line in zip(range(28,479),f,strict=True):
            t,v,w,y=json.loads(line)
            assert t==m
            value=R(C(10,5)*C(m-5,5),C(m,5))
            for a,b,c in permutations((5,5,m-10)):
                assert value==R(C(a+b,a)*C(a+c,a),C(m,a))
            with localcontext() as ctx:
                ctx.prec=85
                for z in gaps(m,v,w):
                    assert z>0
                    low=min(low,z)
                    count+=1
            for i in range(3):
                a=v[:]
                a[i]=1
                bad+=reject(V.parameters,m,a,w)
            for i in range(4):
                a=w[:]
                a[i]=[100001,100000]
                bad+=reject(V.parameters,m,v,a)
            if m in (28,29,50,80,200,255,328,350,477,478):
                for j in (3,4,5,23,35,-1):
                    trial=y[:]
                    trial[j]+=1
                    bad+=reject(V.check,[m,v,w,trial])
                    bad+=reject(A.replay,m,w,trial)
                bad+=reject(V.check,[m,v,w,y[:-1]])
                trial=y[:]
                trial[-1]=-1
                bad+=reject(A.replay,m,w,trial)
    print('thresholds',count,'minimum positive margin',low)
    data=json.loads(Path(__file__).with_name('tail55.json').read_text())
    tail=A.values(data,23)
    for i in range(len(tail)):
        trial=tail[:]
        trial[i]+=1
        bad+=reject(A.replay,502,None,trial)
    assert A.values(data,-1)[10]<0
    print('rejections',bad,'and a negative multiplier one step below the ray')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for seed in [55,195,205]:direct(seed)
    for m in (28,478,479,1250,10000):paired(m)
    controls()
