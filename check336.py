"""Independent checks for the projection and occupation estimates (24 orbitals)."""
from itertools import combinations
from random import Random
from fractions import Fraction as Q
import numpy as np
from integer import wedge, norm
from split import matrix
from six import density
from balanced24 import paired

def split(X,j):
    data=matrix(X,j)
    rows=list(combinations(range(24),j))
    cols=sorted({J for I,J in data})
    # Compress only zero columns, leaving all two-form directions present.
    M=np.zeros((len(rows),len(cols)),dtype=complex)
    r={I:i for i,I in enumerate(rows)}
    c={J:i for i,J in enumerate(cols)}
    for (I,J),(a,b) in data.items():
        M[r[I],c[J]]=complex(a,b)
    return M/np.sqrt(norm(X))

def occupations(X):
    A,B=split(X,1),split(X,2)
    R=A@A.conj().T
    u,V=np.linalg.eigh(B@B.conj().T)
    assert abs(u.sum()-15)<1e-10
    first,second=zip(*combinations(range(24),2))
    g=np.zeros((len(u),24,24),dtype=complex)
    g[:,first,second]=V.T
    g[:,second,first]=-V.T
    G=(g@g.conj().transpose(0,2,1))*u[:,None,None]
    slack=np.linalg.eigvalsh(R-G).min()
    assert slack>-1e-11
    assert abs(np.linalg.norm(G.sum(axis=0)-5*R))<1e-11
    wrong=np.linalg.eigvalsh(R-10*G).min()
    assert wrong<-.001
    print("largest eigenvalue %.9f, minimum slack %.9g, wrong factor %.6f"%
          (u[-1],slack,wrong))

def conditional(X):
    for i in (0,5,11,21):
        U={k:z for k,z in X.items() if not k&(1<<i)}
        W=wedge(U,U)
        ix=[(j,) for j in range(24) if j!=i]
        def flatnorm(Y,Q):
            data=density(Y,1)
            R=np.array([[complex(*data.get((j,k),(0,0))) for k in ix] for j in ix])
            return norm(Y)-np.diag(Q.conj().T@R@Q).real
        data=density(U,1)
        M=np.array([[complex(*data.get((j,k),(0,0))) for k in ix] for j in ix])
        _,Z=np.linalg.eigh(M)
        T=Z@np.fft.fft(np.eye(23),norm="ortho")
        s=flatnorm(U,T)/norm(U)
        v=flatnorm(W,T)/norm(W)
        assert max(abs(s-17/23))<1e-12
        assert abs(sum(v)-11)<1e-11
        assert abs(sum(s*s)-17**2/23)<1e-11
    print("four prescribed first orbitals: conditional avoidance factors 17/23 and sum 11")

if __name__=="__main__":
    rng=Random(336)
    X={sum(1<<i for i in rng.sample(range(24),6)):
       (rng.randint(-4,4),rng.randint(-4,4)) for _ in range(86)}
    occupations(X)
    conditional(X)
    P=paired(3)
    occupations(P)
    W=wedge(P,P)
    assert Q(norm(W),norm(P)**2)==Q(84,11)
    assert all(2*sum(norm({k:v}) for k,v in W.items() if k&(1<<i))==norm(W)
               for i in range(24))
    print("paired trial and all first-slot occupation counts passed")
