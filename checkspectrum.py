"""Additional operator and corruption checks. Run with Python 3.10+."""
from itertools import product,combinations,permutations
from math import factorial, prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from random import Random
from decimal import Decimal as D, localcontext
import gzip
import json
from integer import adjoint,wedge,norm,inner,mult,plus,scale

import verifyspectrum as V
import replayspectrum as A

phase=[(1,0),(0,1),(-1,0),(0,-1)]


def combine(terms):
    z={}
    for c,x in terms:
        for i,w in x.items():plus(z,i,mult(w,c))
    return z


def removal(m,q,s):
    n=2*m
    def basis(i):return {1<<i:(1,0)}
    # Orthogonal modes with overlapping orbital supports and varying weights.
    g=[{(1<<i)+(1<<(m+(i+j)%m)):scale(phase[(i*j+j*j+i)%4],1+((i+2*j)%m)%3)
        for i in range(m)} for j in range(s)]
    W=norm(g[0])
    assert all(inner(u,v)==(int(i==j)*W,0) for i,u in enumerate(g) for j,v in enumerate(g))
    v=[[adjoint(basis(i),u) for i in range(n)] for u in g]
    rng=Random(100*m+10*q+s)
    X={}
    for u in g:
        for I in combinations(u,q):
            plus(X,sum(I),scale(phase[rng.randrange(4)],rng.randrange(1,6)))
    for _ in range(24):
        plus(X,sum(1<<i for i in rng.sample(range(n),2*q)),(2,-1))
    # Form all ordered removal words, with repeated indices.
    levels=[{():X}]
    for r in range(1,q+2):
        levels.append({key+(j,):adjoint(u,z) for key,z in levels[-1].items() for j,u in enumerate(g)})
    T=[sum(map(norm,level.values())) for level in levels]
    assert T[-2]>0 and T[-1]==0
    def second_moment(coefs):
        # Integrate the squared norm of a homogeneous Gaussian polynomial.
        pooled={}
        for key,z in coefs:
            w=pooled.setdefault(tuple(key.count(i) for i in range(s)),{})
            for t,a in z.items():plus(w,t,a)
        return sum(norm(z)*prod(map(factorial,key)) for key,z in pooled.items())
    wrong=0
    for r in range(1,q+1):
        M=levels[r]
        A0=E=D0=diag=0
        for key in levels[r-1]:
            Y=[M[key+(i,)] for i in range(s)]
            A0+=norm(combine(((1,0),wedge(x,y)) for x,y in zip(g,Y)))
            for p in range(n):
                h=[[adjoint(a[p],y) for y in Y] for a in v]
                for i,j in product(range(s),repeat=2):
                    E+=norm(h[i][j])
                    D0+=inner(h[i][j],h[j][i])[0]
                    if i==j:diag+=norm(h[i][j])
        assert T[r]**2<=T[r-1]*A0
        assert A0==W*T[r]+T[r+1]-D0
        if D0!=diag:
            assert A0!=W*T[r]+T[r+1]-(2*diag-D0)
            wrong+=1
        assert factorial(r+1)*T[r+1]==second_moment(levels[r+1].items())
        L=sum(second_moment((key+(i,),adjoint(a[p],y))
                           for key,y in M.items() for i,a in enumerate(v)) for p in range(n))
        assert L==factorial(r)*(E+r*D0)
        assert 2*(r+1)*T[r+1]<=(m-q+r+1)*(E+r*D0)
    assert wrong>0
    print('ordered words',m,q,s,'wrong crossed signs rejected',wrong)

def direction(m,r):
    # A nonuniform mode eigenvector with chosen pair phases. Add singles too.
    pp=[3<<(2*i) for i in range(m)]
    a,b=m-1-r*r,r*(m-2)
    X={pp[i]+pp[j]:scale(phase[(i+j)%4],b if i==0 else a)
       for i,j in combinations(range(m),2)}
    X[1+4+16+64]=(1,-3)
    g={p:scale(phase[i%4],r if not i else 1) for i,p in enumerate(pp)}
    w=adjoint(g,X)
    M,N=norm(X),norm(g)
    d=R(norm(w),M*N)
    assert d>1
    assert adjoint(w,X)=={i:scale(c,d*M) for i,c in g.items()}
    for p,h in g.items():
        Z=adjoint({p:(1,0)},X)
        v={i:c for i,c in g.items() if i!=p}
        Y={i:c for i,c in X.items() if not i&p}
        z=R(norm(Z),M)
        assert inner(Y,wedge(v,Z))==scale(h,d*M-norm(Z))
        assert adjoint({p:(1,0)},w)==adjoint(v,Z)
        assert norm(wedge(v,Z))<=norm(v)*norm(Z)+norm(adjoint(v,Z))
        t=R(norm({p:h}),N)
        assert t*(d*d-(2*d-1)*z*z)<=(d+z)*z*(1-z)
        assert t<=(d+1)/(2*d-1)**2
    print('mode',m,r,'eigenvalue',d)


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
    cases=set()
    thresholds=(160,66,44,35,29,26,24,22,20,19,18,18)
    for m in range(28,171):
        for k in range(7,(m-3)//2+1):
            l=m-3-k
            if any(k>=a and l>=b for a,b in enumerate(thresholds,7)):continue
            cases.add((k,l))
    import verify231
    prev=set(verify231.targets())
    now=set(V.targets())
    assert prev.isdisjoint(now) and prev|now==cases and len(cases)==295
    bad=total=ne=0
    small=1
    with gzip.open(Path(__file__).with_name('spectrum.jsonl.gz'),'rt') as f:
        for pair,line in zip(V.targets(),f,strict=True):
            record=json.loads(line)
            k,l,v,w,h,Y=record
            m=k+l+3
            assert (k,l)==pair
            f0=R(C(k+3,3)*C(l+3,3),C(m,3))
            for a,b,c in permutations([3,k,l]):
                assert R(C(m-c,a)*C(m-b,a),C(m,a))==f0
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
                bad+=reject(V.check_edge,q,m,cap,30)
            # Perturb precisely one of the two new scalar coefficients.
            caps,_=V.parameters(k,l,v,w)
            rows,sizes=V.system(k,l,caps,h)
            idx=5+sizes.index(2)-2+(k%2)
            y=Y[:]
            y[idx]+=1
            bad+=reject(V.check,[k,l,v,w,h,y])
            if (k,l) in [(9,27),(10,19),(11,15),(13,13),(16,17),(17,17)]:
                bad+=reject(A.replay,k,l,w,h,y)
                bad+=reject(A.replay,k,l,w,[h[0]+1,h[1]],Y)
                bad+=reject(V.check,[k,l,v,w,h,Y[:-1]])
                y=Y[:]
                y[-1]=-1
                bad+=reject(V.check,[k,l,v,w,h,y])
                bad+=reject(A.replay,k,l,w,h,y)
    print(len(cases),'cases partitioned;',ne,'excess counts;',
          total,'decimal tests; minimum',small,';',bad,'rejections')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for m in (7,9,12):direction(m,2)
    for t in ((6,3,2),(7,3,3),(7,4,4)):removal(*t)
    main()
