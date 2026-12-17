"""Numerical diagnostic only: two-stage choice of bases in (1) of compare22.md."""
import numpy as np
from itertools import combinations
from numpy.linalg import eigh,norm

def product(A,B):
    return np.array([A[i,j]*B[k,l]-A[i,k]*B[j,l]+A[i,l]*B[j,k]
                     +A[k,l]*B[i,j]-A[j,l]*B[i,k]+A[j,k]*B[i,l]
                     for i,j,k,l in combinations(range(len(A)),4)])

def norm2(A):
    return norm(A)**2/2

def flat(A):
    _,V=eigh(A@A.conj().T)
    return V@np.fft.fft(np.eye(len(A)),norm="ortho")

def change(A,Q):
    return Q.conj().T@A@Q.conj()

def check(n):
    rng=np.random.default_rng(n+335)
    def sample():
        U=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        V=U-U.T
        return V/np.sqrt(norm2(V))
    A,B=sample(),sample()
    W=norm(product(A,B))**2
    Q=flat(A)
    A,B=change(A,Q),change(B,Q)
    assert np.ptp(np.sum(abs(A)**2,axis=1))<1e-12
    left=right=old=0
    for i in range(n):
        keep=np.arange(n)!=i
        U,V=A[keep][:,keep],B[keep][:,keep]
        Q=flat(U)
        X,Y=change(U,Q),change(V,Q)
        for j in range(n-1):
            keep2=np.arange(n-1)!=j
            C,D=X[keep2][:,keep2],Y[keep2][:,keep2]
            left+=norm(product(C,D))**2
            right+=norm2(C)*norm2(D)
            old+=norm2(U[keep2][:,keep2])*norm2(V[keep2][:,keep2])
            assert abs(norm2(C)-(n-2)*(n-3)/(n*(n-1)))<1e-12
    expected=((n-2)*(n-3))**2/(n*(n-1))
    assert abs(left-(n-4)*(n-5)*W)<1e-10
    assert abs(right-expected)<1e-10 and abs(old-expected)>1e-5
    print(n,"orbitals: product sum and averages passed; skipping second change errs by %.6g"%abs(old-expected))

for n in (8,10,12):
    check(n)
