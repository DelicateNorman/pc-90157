"""Supplementary exact exterior and altered-certificate tests."""
from decimal import Decimal as D, localcontext
from math import comb as C,prod
from itertools import permutations
from fractions import Fraction as R
from pathlib import Path
from random import Random
import json
from integer import adjoint,wedge,inner,norm
from split import star,matrix,mm,subsets
import verifycentral8 as V
import replaycentral8 as A
import replaywide8 as B


def gaps(k,u,w):
    m=2*k+4
    u=[*u,u[-1]]
    w=[w[0],w[1],w[1],w[2],w[3],w[3]]
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(4,k,k)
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



def direct(seed):
    n=20
    rng=Random(seed)
    def sample(b):
        z={sum(1<<i for i in rng.sample(range(n),b)):
           (rng.randint(-4,4),rng.randint(-5,3)) for _ in range(16)}
        z[(1<<b)-1]=(2,-3)
        z[((1<<b)-1)<<(n-b)]=(-1,3)
        return z
    X,Y=sample(8),sample(10)
    for Z in (X,Y):
        b=next(iter(Z)).bit_count()
        t=[norm(mm(star(matrix(Z,h)),matrix(Z,h))) for h in range(b+1)]
        assert t==t[::-1]
        weights=[]
        for h in range(b+1):
            v=sum((-1)**i*C(b-i,h)*t[i] for i in range(b+1))
            for i,s in enumerate(weights):v-=s*C(b-i,h-i)*C(2*b-h-i,b-i)
            weights.append(R(v,C(2*b-2*h,b-h)))
        assert min(weights)>=0 and sum(weights)==norm(Z)**2 and not any(weights[1::2])
        assert norm(wedge(Z,Z))==weights[0]*C(2*b,b)
        for h in range(b+1):
            assert t[h]==sum(s*sum((-1)**p*C(b-i,p)**2*C(i,h-p)
                                   for p in range(h+1)) for i,s in enumerate(weights))
    for Z in (X,Y):
        b=next(iter(Z)).bit_count()
        t=[norm(mm(star(matrix(Z,h)),matrix(Y,h))) for h in range(b+1)]
        L=H=P=Q=0
        for mask in subsets(n,8):
            u={mask:(1,0)}
            A1=wedge(adjoint(u,Z),Y)
            B1=wedge(Z,adjoint(u,Y))
            L+=norm(A1)
            H+=norm(B1)
            x,y=inner(A1,B1)
            P+=x
            Q+=y
        assert L==sum((-1)**i*C(b-i,8)*a for i,a in enumerate(t))
        assert H==sum((-1)**i*C(10-i,8)*a for i,a in enumerate(t))
        assert not Q and P==sum((-1)**i*C(i,8)*a for i,a in enumerate(t))
        if Z==Y:assert P==L==H and t[9]>0
    print('direct self weights and eighth-order removals',seed)


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted altered data')


def check():
    bad=total=counts=0
    with Path(__file__).with_name('central8.jsonl').open() as f:
        for i,line in zip(range(12,37),f,strict=True):
            record=json.loads(line)
            k,t,v,w,h,Y=record
            m=4+2*k
            assert i==k and m>=28
            f0=R(C(4+k,4)**2,C(m,4))
            for a,b,c in permutations([4,k,k]):
                assert R(C(a+b,a)*C(a+c,a),C(m,a))==f0
            for d in range(1,5):
                assert m-4-k==k and 0<=4-d<=3
                assert R(C(k+4-d,k)*C(m-k,4-d),C(m,4-d))==R(C(k+4-d,k)*C(m-4+d,k),C(m,k))
            with localcontext() as ctx:
                ctx.prec=80
                for g in gaps(k,v,w):
                    assert g>0
                    total+=1
            cap=R(*w[-1])
            counts+=int(C(k*2,2)/(cap*h/1000))-1
            for j in range(3):
                vv=v[:]
                vv[j]=1
                bad+=reject(V.parameters,k,vv,w)
            for j in range(4):
                ww=w[:]
                ww[j]=[10001,10000]
                bad+=reject(V.parameters,k,v,ww)
            bad+=reject(V.check_edge,k,m,cap,200)
            # Change a self-transfer or spectral multiplier and try a wrong threshold.
            z=Y[:]
            z[5+k//2]+=1
            bad+=reject(V.check,[k,t,v,w,h,z])
            bad+=reject(A.replay,k,t,w,h,z)
            bad+=reject(V.check,[k,t,v,w,h+1,Y])
            bad+=reject(A.replay,k,t,w,h+1,Y)
            z=Y[:]
            z[-1]=-1
            bad+=reject(V.check,[k,t,v,w,h,z])
            bad+=reject(A.replay,k,t,w,h,z)
            bad+=reject(V.check,[k,t,v,w,h,Y[:-1]])
    print(counts,'excess counts;',total,'decimal tests;',bad,'rejections',flush=True)


def corners():
    data=json.loads(Path(__file__).with_name('wide8.json').read_text())
    cuts=[9481,364,195,138,108,91,79,71,64,59,56,52,50,47,45,44,42,41,40,39,38,37,37]
    for k,l in enumerate(cuts,15):
        B.at(data,k,l)
        assert all(B.value(p,k,l)>0 for pair in data for p in pair)
    assert any(B.value(n,36,36)*B.value(d,36,36)<0 for n,d in data)
    assert any(B.value(n,15,9480)*B.value(d,15,9480)<0 for n,d in data)
    print('23 corners and two sign boundaries')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    corners()
    check()
    direct(57)
    direct(99)
