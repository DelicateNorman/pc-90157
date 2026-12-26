"""Small exterior-algebra controls. Requires NumPy."""
import numpy as np
from itertools import combinations
from math import comb
from functools import cache
from checkprimitive80 import prodw,add,power,mass
rng=np.random.default_rng(121856)

@cache
def basis(n,p):
    return [sum(1<<i for i in h) for h in combinations(range(n),p)]

def sample(n,p):
    return {u:complex(*rng.integers(-2,3,size=2)) for u in basis(n,p)}

def remove(u,v):
    a={}
    for i in v:
        if i&u==u:
            a[i-u]=v[i]*(-1)**sum(((i-u) & ((1<<k)-1)).bit_count() for k in range(u.bit_length()) if (u>>k)&1)
    return a

def star(n,v):
    return {(1<<n)-1-u:x.conjugate()*(-1)**sum(((1<<k)-1-u% (1<<k)).bit_count() for k in range(n) if u>>k&1) for u,x in v.items()}

def matrix(n,r,t,op):
    x=np.zeros((comb(n,t),comb(n,r)),complex)
    ix={v:a for a,v in enumerate(basis(n,t))}
    for k,u in enumerate(basis(n,r)):
        for j,s in op(u).items():x[ix[j],k]=s
    return x

def mult(n,r,p,X):return matrix(n,r,r+p,lambda u:prodw({u:1},X))
def reduced(n,r,p,X):
    if r>p:return np.zeros((comb(n,r),comb(n,r)),complex)
    Z=matrix(n,r,p-r,lambda u:remove(u,X))
    return Z.T@Z.conj()
@cache
def plus(n,r):
    lookup={v:i for i,v in enumerate(basis(n,r+1))}
    return [([j for j,u in enumerate(basis(n,r)) if not u>>k&1],
             [lookup[u+(1<<k)]for u in basis(n,r) if not u>>k&1],
             np.array([(-1)**(u% (1<<k)).bit_count() for u in basis(n,r) if not u>>k&1]))
             for k in range(n)]
def step(n,p,q,T,down=False):
    out=np.zeros((comb(n,p+1-2*down),comb(n,q+1-2*down)),complex)
    for (i,a,u),(j,b,v) in zip(plus(n,p-down),plus(n,q-down)):
        if down:i,a,j,b=a,i,b,j
        out[np.ix_(a,b)]+=T[np.ix_(i,j)]*np.outer(u,v)
    return out

def check(n,p,X,Y,paired):
    q=n-2*p
    W=lambda r:mult(n,r,p,X)
    def N(r,A,B):return (-1)**r*matrix(n,r,r+p,lambda u:star(n,prodw(remove(u,A),B)))
    Z=star(n,prodw(X,Y))
    N2=N(2,X,Y)+N(2,Y,X)
    N3=N(3,X,Y)+N(3,Y,X)
    Z3=mult(n,3,p,Z)
    U=step(n,p+2,2,N2)
    assert np.array_equal(U,2*N3+Z3)
    assert not np.array_equal(U,-2*N3+Z3)
    if paired:
        z=next(iter(Z.values()))/next(iter(X.values()))
        for r in (2,3):
            for A,B,d in [(X,Y,p),(Y,X,q)]:
                assert np.array_equal(W(r).conj().T@N(r,A,B),z*reduced(n,r,d,A)*mass(X)/mass(A))
    B=reduced(n,2,p,X);rho=reduced(n,1,p,X);R3=reduced(n,3,p,X)
    up=lambda d,A:step(n,d,d,A)
    down=lambda d,A:step(n,d,d,A,True)
    I=np.eye(comb(n,3))
    D=W(3).conj().T@W(3)
    L=up(2,B)
    J=up(2,up(1,rho))/2
    assert np.array_equal(D,mass(X)*I-J+L-R3)
    alpha=(p-2)/(n-4);beta=-alpha*(p-1)/(n-3)
    A=R3-alpha*L-beta*J
    A-=A.trace()/len(A)*I
    assert np.max(abs(down(3,A)))<1.e-8
    # Product residual and the two contraction identity.
    C=down(2,B@B)
    assert abs(np.trace(A@L@L))**2<=9*np.trace(A@A).real*np.trace(C@C).real+1.e-6
    out=step(n,p+2,2,step(n,p+3,3,W(3)@A,True),True)/2
    cols={t:i for i,t in enumerate(basis(n,3))}
    def second(u):
        res={}
        for s in basis(n,2):
            if s&u:continue
            fac=(-1)**((u-1)&s).bit_count()
            z={t:fac*A[i,cols[s|u]] for i,t in enumerate(basis(n,3))}
            res=add(res,prodw(z,remove(s,X)))
        return res
    ref=matrix(n,1,p+1,second)
    assert np.max(abs(out-ref))<1.e-7
    return int(np.linalg.norm(out)>1.e-6)
def main():
    total=hits=0
    for p,q in ((4,2),(4,4)):
        n=2*p+q
        for _ in range(5):
            hits+=check(n,p,sample(n,p),sample(n,q),False);total+=1
        hits+=check(n,p,power(n//2,p//2),power(n//2,q//2),True);total+=1
    assert hits>=10
    print('exterior identities, nonzero double contractions',total,hits)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
