"""Supplementary numerical checks of the matrix tests on complex states."""
import numpy as np
from itertools import combinations
from functools import cache
from math import comb
@cache
def keys(d,k):return tuple(combinations(range(d),k))
def sign(J,K):return (-1)**sum(x>y for x in J for y in K)

@cache
def index(d,k,h):
    A={v:i for i,v in enumerate(keys(d,k))}
    pairs=[[(A.get(tuple(sorted(I+J)),-1),sign(I,J)) for J in keys(d,k-h)] for I in keys(d,h)]
    return np.array(pairs).transpose(2,0,1)

def split(z,d,k,h):
    pos,s=index(d,k,h)
    return np.append(z,0)[pos]*s

def dual(z,d,k):
    return np.array([z[i].conjugate()*sign(I,tuple(j for j in range(d) if j not in I))
                     for i,I in enumerate(keys(d,k))][::-1])

def check(z,d,k,idx,w):
    m=d//2;n=k//2
    z=z/np.linalg.norm(z)
    p=n/m;b=1-2*p
    def adj(A):return A.conj().T
    def gram(A):return A@adj(A)
    def density(u,k,h):return gram(split(u,d,k,h))
    rho=density(z,k,1)
    Y,V=np.linalg.eigh(density(z,k,2))
    mode=V[:,idx].T
    y=Y[idx]
    G=np.array([split(g,d,2,1) for g in mode])
    E=np.array([gram(g) for g in G])
    r=sum(x*h for x,h in zip(w,E))
    P=sum(x*z*h for x,z,h in zip(w,y,E))
    F=sum(x*g@r.T@adj(g) for x,g in zip(w,G))
    Frho=sum(x*g@rho.T@adj(g) for x,g in zip(w,G))
    def lists(u,j):
        X=split(u,d,j,1)
        H=split(u,d,j,2)
        R=[g.conj()@H for g in mode]
        I,S=index(d,j-1,1)
        def raises(v):
            M=np.zeros((d,comb(d,j-1)+1),complex)
            for a in range(d):np.add.at(M[a],I[a],S[a]*v)
            return M[:,:-1]
        return X,sum(x*h@raises(v) for x,h,v in zip(w,G,R))
    X,L=lists(z,k)
    dualZ=dual(z,d,k)
    H,M=lists(dualZ,d-k)
    I=np.eye(d);D=rho-p*I
    assert np.linalg.norm(gram(H)-(I-rho))<1.e-11
    assert np.linalg.norm(L@adj(X)-P)<1.e-11
    assert np.linalg.norm(M@adj(H)-(P+r-r@rho-Frho))<1.e-11
    s=sum(w);T=y@w;U=T+s*b
    B=(r-s*I/m)/2
    a=T/n;h=U/(m-n)
    V=(a*I+B)@X;Q=(h*I+B)@H
    cross=np.vdot(V,L)+np.vdot(Q,M)
    lower=cross.real-(np.vdot(V,V)+np.vdot(Q,Q)).real/2
    top=(np.vdot(L,L)+np.vdot(M,M)).real/2
    def tr(A):return np.trace(A).real
    rhoE=np.array([tr(rho@a) for a in E])
    bound=w**2@(y+(rhoE-rhoE**2)/2)+tr(P@r+r@r/2-rho@(r@r+F)/2)
    assert lower<=top+1.e-11 and top<=bound+1.e-11
    center=(3*h+a)/2-s/m
    explicit=w**2@(y+(rhoE-rhoE**2)/2)+s*(2*T+s*b)/m+tr(B@B)/2+center*tr(D@r)
    assert abs(bound-lower-(explicit-a*T-h*U))<1.e-11
    return top-lower,np.linalg.norm(D@r-r@D)

if __name__=='__main__':
    if not __debug__:raise RuntimeError("assertions required")
    gen=np.random.default_rng(739)
    ncases=noncomm=0
    for m,n in [(4,2),(5,2),(5,3),(6,3),(6,4)]:
        d=2*m;k=2*n
        z=np.array([float(all((i^1) in t for i in t)) for t in keys(d,k)])
        err,_=check(z,d,k,[-1],np.ones(1))
        assert abs(err)<1.e-11
        for _ in range(7):
            v=gen.normal(size=len(z))+1j*gen.normal(size=len(z))
            for idx in [[-1,-2],[-1,-3,-4]]:
                err,c=check(v,d,k,idx,np.arange(4,4-len(idx),-1)/4.)
                ncases+=1
                noncomm+=int(c>1.e-6)
    assert noncomm==ncases
    print("numerical orbital probes",ncases,"noncommuting",noncomm,"paired",5)
