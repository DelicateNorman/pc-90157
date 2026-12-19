"""Complex orbital checks with singles and noncanonical two-mode directions."""
from fractions import Fraction as Q
from random import Random
from integer import indices,wedge,adjoint,mult,plus,add,scale,conj,inner,norm
from split import lin
from checkchordforms32 import example,gram


def perp(x,y):
    a=inner(x,y)
    return norm(x)-Q(mult(conj(a),a)[0],norm(y))


def trial(j,seed):
    rng=Random(seed)
    m=6
    P=[3<<(2*i) for i in range(m)]
    w=[Q(5795,14205)]+[Q(5800,14205)]*5
    g={p:scale((3,(-1)**i*4),w[i]/5) for i,p in enumerate(P)}
    R=max(w)**2
    S=sum(w)
    assert norm(g)==1
    h={p:(rng.randrange(1,6),rng.randrange(1,6)) for p in indices(2)}
    a=inner(g,h)
    for p,z in g.items():plus(h,p,scale(mult(a,z),-1))
    assert inner(g,h)==(0,0) and len(h)==66

    # Perturb the paired form on every determinant, including all singles.
    Y={0:(10000,0)}
    for i in range(j):Y=wedge(g,Y)
    for p in indices(2*j):plus(Y,p,(rng.randrange(1,6),rng.randrange(-4,5)))
    assert any(all(p&t!=t for t in P) for p in Y)
    V=adjoint(g,Y)
    W=adjoint(g,V)
    # Compare every output coefficient including cancellations. Whole
    # adjacent pairs have positive insertion sign in these coordinates.
    for out,k in ((V,1),(W,2)):
        for t in indices(2*j-2*k):
            value=(0,0)
            for p in P:
                if t&p:continue
                if k==1:
                    value=add(value,mult(conj(g[p]),Y[t|p]))
                else:
                    for q in P:
                        if q>p and not t&q:
                            a=conj(mult(g[p],g[q]))
                            value=add(value,scale(mult(a,Y[t|p|q]),2))
            assert out.get(t,(0,0))==value
    def C(i):return Q(i*(m+1-i),m)
    def rem(i,U):return adjoint({1<<i:(1,0)},U)
    G=[rem(i,g) for i in range(12)]
    H=[rem(i,h) for i in range(12)]
    def residual(U,V,k):
        z=x=0
        for p,u in V.items():
            for t,y in zip(P,w):
                c=Q((p&t).bit_count(),2)*norm({p:u})/norm(V)
                x+=c*y
                z+=c*y**2
        v=Q(norm(V),norm(U))
        assert C(k-1)<v<=C(k)
        assert x*x<=(k-1)*z
        assert v<=Q(norm(wedge(g,V)),norm(V))<=1+S*x-x*x-z
        assert (v-1)/(m-k)<=z
        assert Q(norm(adjoint(g,V)),norm(V))>=v-1+2*z
        c=1/(1-z)
        E=[lin((1,rem(p,U)),(-c,wedge(G[p],V))) for p in range(12)]
        t=sum(norm(e) for e in E)/Q(2)
        assert t==norm(U)*(k-c*v)
        return E,c,t

    E,c,t=residual(Y,V,j)
    F,d,u=residual(V,W,j-1)
    A={}
    B={}
    T={}
    mass=0
    for p in range(12):
        A=lin((1,A),(1,adjoint(H[p],E[p])))
        K={}
        for i in range(12):
            for e,z in G[i].items():
                plus(K,e,mult(conj(H[i].get(1<<p,(0,0))),z))
        mass+=norm(K)
        B=lin((1,B),(1,wedge(K,F[p])))
        T=lin((1,T),(Q(1,2),wedge(K,G[p])))
    assert mass<=2*R*norm(h) and norm(T)<=R*R*norm(h)
    assert norm(A)<=4*t*norm(h) and norm(B)<=4*R*u*norm(h)
    assert inner(g,T)!=(0,0)
    U=wedge(T,W)
    assert adjoint(T,W)==adjoint(g,adjoint(T,V))
    rho=C(j-2)*norm(V)/norm(W)
    assert rho<1
    assert perp(U,V)/norm(W)<=norm(T)+rho*perp(adjoint(T,V),W)/norm(V)
    actual=adjoint(h,Y)
    def formula(sign,co,Z):return lin((Q(1,2),A),(sign*c/2,B),(-co*c*d,Z))
    assert actual==formula(-1,1,U)
    assert actual!=formula(1,1,U)
    assert actual!=formula(-1,2,U)
    assert actual!=formula(-1,1,wedge({i:conj(z) for i,z in T.items()},W))
    assert actual!=adjoint(h,Y,True)
    assert perp(actual,V)>0
    return len(Y),len(V),len(W)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    n=g=0
    for m in range(70,101):
        p=[550,700,840,970]+([1110,1300,1600] if m<=82 else [1250,1700,2200])
        x=[14,21,27]+([34,40,48] if m<=82 else [24,32,39])
        for h in p:
            example(m,h)
            n+=1
        for h,e in zip(p[1:],x,strict=True):
            gram(m,h,Q(e,10))
            g+=1
    print('endpoints, perturbations, complex Grams, gap violations',n,2*n,g,g)
    for j in (2,3):
        results=[trial(j,1000*j+i) for i in range(5)]
        assert all(t[0]==len(indices(2*j)) for t in results)
        print('degree, cases, three support sizes, negative tests',2*j,len(results),results,4*len(results))
