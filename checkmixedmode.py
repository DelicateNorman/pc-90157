"""Diagnostic only: mixed complex states of both particle parities."""
import numpy as np
from checkcovarforms32 import mat,basis
from itertools import combinations


def sample(m,n,rng):
    q=m-(n+1)//2+1
    state=np.zeros(len(basis(2*m,n)),complex)
    I={key:i for i,key in enumerate(basis(2*m,n))}
    for pairs in combinations(range(m-n%2),n//2):
        key=tuple(t for b in pairs for t in [2*b,2*b+1])+((2*m-1,) if n%2 else ())
        state[I[key]]=1
    state/=np.linalg.norm(state)
    for trial in range(4):
        M=0
        for _ in range(3):
            z=rng.normal(size=len(state))+1j*rng.normal(size=len(state))
            z=state+z/np.linalg.norm(z)*(trial+1)/12
            A=mat(z/np.linalg.norm(z),2*m,n,2)
            M+=A@A.conj().T/3
        y,G=np.linalg.eigh(M)
        assert abs(y.sum()-n*(n-1)/2)<1e-10 and y[-1]>1
        for v,g in zip(y,G.T):
            if v>1:
                s=np.linalg.svd(mat(g,2*m,2,1),compute_uv=False)[0]**2
                assert (v-1)*s<(q-1)/(4*q)
    return 4

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    rng=np.random.default_rng(39028)
    print('mixed samples',sum(sample(m,n,rng) for m,n in [(4,4),(4,6),(5,5),(5,7),(6,8),(6,9)]))
