"""Sparse complex exterior calculus with independent determinant signs."""
from itertools import combinations
from math import sqrt, comb
from random import Random
rng = Random(7091957)
def inner(a,b):
    return sum(z.conjugate()*b.get(k,0) for k,z in a.items())
def norm2(a): return inner(a,a).real
def add(a,b,x=1):
    out=a.copy()
    for k,z in b.items(): out[k]=out.get(k,0)+x*z
    return {k:z for k,z in out.items() if abs(z)>1e-15}
def scale(x,a): return {k:x*z for k,z in a.items() if x*z}
def unit(a): return scale(1/sqrt(norm2(a)),a)
def sign(i,j): return (-1)**sum(y<x for x in i for y in j)
def prod(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            if set(i).isdisjoint(j):
                k=tuple(sorted(i+j))
                out[k]=out.get(k,0)+sign(i,j)*x*y
    return out
def ct(a,b):
    out={}
    for i,x in a.items():
        for k,y in b.items():
            if set(i).issubset(k):
                j=tuple(z for z in k if z not in i)
                out[j]=out.get(j,0)+sign(i,j)*x.conjugate()*y
    return out
def check(m,p,nactive,uniform=False):
    g=unit({(2*j,2*j+1):1 if uniform else rng.random()+1 for j in range(nactive)})
    gp={k:x**3 for k,x in g.items()}; ga=inner(g,gp)
    e=max(g.values())**2
    Om=sqrt(max(0,e*(e-1/m)))
    h=add(gp,g,-ga)
    X=unit({tuple(sorted(rng.sample(range(2*nactive),4)))+tuple(range(2*nactive,2*nactive+p-4)):
            complex(rng.gauss(0,1),rng.gauss(0,1)) for _ in range(10)})
    gx=prod(g,X); d=norm2(gx); P=prod(g,g); px=prod(P,X)
    Q=unit(px); D=norm2(px); H=(p//2+2)*(m-1-p//2)/m
    q=sqrt(max(0,H-D/d)); N=comb(2*m-p,2)
    def F(w): return inner(Q,prod(w,gx))
    def S(w):
        o={}
        for (a,b),x in w.items():
            c,f=a^1,b^1
            a0=a&~1; b0=b&~1
            u=(-1)**(a%2+b%2)*g.get((a0,a0+1),0)*g.get((b0,b0+1),0)
            if u: o[min(c,f),max(c,f)]=x*u*(1 if c<f else -1)
        return o
    assert norm2(add(S(g),gp,-1))<1e-22
    assert abs(F(g)-sqrt(D))<1e-10 and abs(F(h))<=Om*sqrt(d)*q+1e-10
    assert abs(F(scale(1j,h))-1j*F(h))<1e-10
    vec=unit(add(g,{(0,1):1},-1))
    rc=0; agg={}; w2=t2=f2=0
    for pair in combinations(range(2*m),2):
        v=add({pair:1},vec,-2*vec.get(pair,0))
        f2+=abs(F(v))**2
        if pair==(0,1):
            assert norm2(add(v,g,-1))<1e-22
            continue
        sv=S(v); agg=add(agg,prod(sv,v))
        T=ct(sv,Q); W=prod(v,X)
        rc+=inner(T,W); t2+=norm2(T); w2+=norm2(W)
    assert f2<=H*d+1e-10
    assert norm2(add(add(agg,P,2),prod(gp,g)))<1e-22
    assert abs(w2-(N-d))<1e-8
    assert abs(rc+(2+ga)*sqrt(D)+F(h))<1e-10
    assert t2<=comb(p+4,2)*e**2+1e-10
    loss=abs(rc)**2/w2
    assert t2+1e-10>=loss>=max(0,2*sqrt(D)-Om*sqrt(d)*q)**2/(N-d)-1e-10
    assert loss>=d/(N-d)*max(0,4*(H-q*q)-2*Om*H)-1e-10
    print(2*m,p,uniform,'D',round(D,6),'loss',round(loss,9),'imag',round(rc.imag,9))
    return rc.imag
assert max(abs(check(*a)) for a in [(10,4,5,True),(10,4,5),(35,20,5),(35,30,7)])>1e-9
