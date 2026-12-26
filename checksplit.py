"""Small complex exterior-algebra controls of the two weighted pairings."""
from itertools import combinations
import numpy as np

def adj(a):return a.conj().T
def tr(a):return np.trace(a)
def close(x,y):assert np.allclose(x,y,atol=1.e-9,rtol=1.e-10)
def test(n,seed):
    rng=np.random.default_rng(seed)
    def rand(m):return rng.standard_normal((m,m))+1j*rng.standard_normal((m,m))
    pairs=list(combinations(range(n),2))
    triples=list(combinations(range(n),3))
    r=len(pairs);m=len(triples)
    T=np.zeros((r*n,m))
    for j,t in enumerate(triples):
        for a,i in enumerate(t):T[n*pairs.index(t[:a]+t[a+1:])+i,j]=(-1)**a
    close(adj(T)@T,3*np.eye(m))
    A=rand(m)
    A=(A+adj(A))*np.array([[not set(i).intersection(j) for j in triples] for i in triples])
    close(np.einsum('ijlj->il',(T@A@adj(T)).reshape(r,n,r,n)),0)
    Q=rand(n);Q=Q+adj(Q);Q-=np.eye(n)*tr(Q)/n
    L=np.zeros((m,m),complex)
    for i,t in enumerate(triples):
        for j,k in enumerate(t):
            for u in range(n):
                v=t[:j]+t[j+1:]
                if u in v:continue
                L[triples.index(tuple(sorted(v+(u,)))),i]+=Q[u,k]*(-1)**(j+sum(a<u for a in v))
    G=np.linalg.qr(rand(r))[0]
    energies=np.sort(rng.uniform(0,6,r))
    if seed%2:energies[:r//2]=0
    B=(G*energies)@adj(G)
    h=.17
    U=adj(T)@np.kron(B,np.eye(n))@T
    modes=[]
    for col in G.T:
        b=np.zeros((n,n),complex)
        for (i,j),a in zip(pairs,col):b[i,j]=a;b[j,i]=-a
        modes.append(b@adj(b))
    R=np.kron(adj(G),np.eye(n))@T
    Y=R@A@adj(R)
    K=np.eye(r*n)-R@adj(R)
    norm=lambda a:np.sum(abs(a.reshape(r,n,r,n))**2,axis=(1,3))
    overlaps=np.real([[tr(a@b)for b in modes]for a in modes])
    close(norm(K),overlaps)
    u=energies-h
    C=np.kron(np.diag(u),np.eye(n))
    close(tr(A@U@U),-tr(Y@C@K@C))
    close(tr(A@L@U),tr(Y@np.kron(np.diag(u),Q)))
    theta=tr(A@A).real; s=tr(A@A@U).real
    for k in (0,.15,.46):
        P=1+k*(energies[:,None]+energies[None,:])
        gain=9*theta+6*k*s
        close(np.sum(norm(Y)*P),gain)
        w=u*u
        assert abs(tr(A@U@U))**2<=gain*np.sum(w[:,None]*w[None,:]*overlaps/P)+1.e-8
        assert abs(tr(A@L@U))**2<=gain*tr(Q@Q).real*sum(w/(1+2*k*energies))+1.e-8
    assert abs(tr(A@U@U))>1.e-8 and abs(tr(A@L@U))>1.e-8

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for n in (6,7,8,9):
        for seed in range(4):test(n,seed)
    print('complex primitive tests',16,'weights per test',3)
