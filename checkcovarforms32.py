"""Numerical cross-check on complex forms. No spectral bound uses these samples."""
from itertools import combinations
from functools import cache
import numpy as np
from numpy import linalg as la

@cache
def basis(n,p):
    return list(combinations(range(n),p))

@cache
def split(n,p,k):
    left=basis(n,k)
    right=basis(n,p-k)
    whole={t:i for i,t in enumerate(basis(n,p))}
    out=[]
    for i,a in enumerate(left):
        for j,b in enumerate(right):
            u=a+b
            if len(set(u))==p:
                out.append((i,j,whole[tuple(sorted(u))],(-1)**sum(x>y for x in a for y in b)))
    return np.array(out).T

def mat(x,n,p,k):
    i,j,b,s=split(n,p,k)
    w=np.zeros((len(basis(n,k)),len(basis(n,p-k))),complex)
    w[i,j]=s*x[b]
    return w

def raise_by(y,n,p,k):
    # Matrix of X -> X wedge y, from k to p.
    i,j,b,s=split(n,p,k)
    w=np.zeros((len(basis(n,p)),len(basis(n,k))),complex)
    w[b,i]=s*y[j]
    return w

def gamma(E,x,n,p):
    i,j,b,s=split(n,p,1)
    y=(E@mat(x,n,p,1))[i,j]*s
    out=np.zeros_like(x)
    np.add.at(out,b,y)
    return out

def rho(x,n,p):
    y=mat(x,n,p,1)
    return y@y.conj().T

def probe(rng,n,p,s):
    N=len(basis(n,p))
    z=rng.normal(size=N)+1j*rng.normal(size=N)
    z/=la.norm(z)
    M=mat(z,n,p,2)
    w,U=la.eigh(M@M.conj().T)
    w=w[-s:]
    modes=U[:,-s:].T
    E=sum(rho(u,n,2) for u in modes)
    out=gamma(E,z,n,p)
    H=np.zeros_like(z)
    after=0.
    correction=0.
    for g,y in zip(modes,w):
        h=g.conj()@M
        H+=raise_by(h,n,p,2)@g
        assert abs(la.norm(h)**2-y)<1e-12
        after+=np.vdot(h,gamma(E,h,n,p-2)).real
        correction+=y*np.vdot(g,gamma(E,g,n,2)).real
    T=sum(w)
    assert abs(np.vdot(z,H)-T)<1e-12
    assert abs(correction-np.trace(E@sum(y*rho(g,n,2) for g,y in zip(modes,w))))<1e-12
    assert abs(np.vdot(H,out)-after-correction)<1e-12
    assert abs(np.vdot(H,out)-after+correction)>.01
    assert abs(np.vdot(H,gamma(E.T,z,n,p))-after-correction)>1e-6
    z0=np.vdot(z,out).real
    v=la.norm(H-T*z)**2/T
    assert v>1e-10
    assert abs(after+correction-T*z0)<=np.sqrt(v*T)*la.norm(out-z0*z)+1e-12
    assert correction/T>=(2+2*(s-1)*w[0]/w[-1])/n-1e-12
    # Cauchy with the identity, using the actual eigenvalues.
    e=la.eigvalsh(E)[-1]
    assert la.norm(out-z0*z)<=min(p*e/2,s)+1e-12

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    rng=np.random.default_rng(1926)
    count=0
    for n,p in [(9,4),(10,6),(12,8)]:
        for s in (1,2,3,5,8):
            probe(rng,n,p,s)
            count+=1
    print('complex covariance samples',count,'sign and transpose controls',2*count)
