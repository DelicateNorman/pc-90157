"""Numerical controls for the mixed orbital argument. No proof step uses these."""
from checkorbit86 import keys,split,dual,index
from math import comb
import numpy as np

def adj(A):return A.conj().T
def sq(A):return np.vdot(A,A).real

def sample(rng,ks):
    m=sum(ks)
    d=2*m
    states=[]
    # Different particle counts and several unrelated orbital frames.
    for _ in range(3):
        Q,_=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
        pos=0
        for n in ks:
            k=2*n
            z=np.linalg.det(Q[np.array(keys(d,k)),pos:pos+k])
            states.append((z,k))
            pos+=k
    return states

def test(states,s):
    d=sum(k for _,k in states[:3])
    m=d//2
    I=np.eye(d)
    def avg(items):return sum(items)/len(states)
    def mat(z,k,h):
        a=split(z,d,k,h)
        return a@adj(a)
    mu=avg(mat(z,k,1) for z,k in states)
    assert sq(mu-I/3)<1e-24
    u=avg(mat(z,k,2) for z,k in states)
    y,V=np.linalg.eigh(u)
    modes=V[:,-s:].T
    G=[split(g,d,2,1) for g in modes]
    E=sum(g@adj(g) for g in G)
    P=sum(t*(g@adj(g)) for t,g in zip(y[-s:],G))
    T=sum(y[-s:])
    U=T+s/3
    B=(E-s*I/m)/2
    def lists(z,k):
        X=split(z,d,k,1)
        R=modes.conj()@split(z,d,k,2)
        idx,sign=index(d,k-1,1)
        def create(r):
            M=np.zeros((d,comb(d,k-1)+1),complex)
            for a in range(d):np.add.at(M[a],idx[a],sign[a]*r)
            return M[:,:-1]
        return X,sum(g@create(r) for g,r in zip(G,R))
    M=[];N=[]
    for z,k in states:
        X,L=lists(z,k)
        H,D=lists(dual(z,d,k),d-k)
        M.append(L@adj(X))
        N.append(D@adj(H))
    A=T*3/m*I+B
    C=U*3/(2*m)*I+B
    loss=0
    for z,k in states:
        X,L=lists(z,k)
        H,D=lists(dual(z,d,k),d-k)
        loss+=(sq(L-A@X)+sq(D-C@H))/(2*len(states))
    assert sq(avg(M)-P)+sq(avg(N)-P-E/3)<1e-23
    gap=T+s/9+s*(T+U)/m+sq(B)/2-3*T*T/m-3*U*U/(2*m)
    assert gap>=loss-1e-11 and max(sq(t-P) for t in M)>1e-7
    # Average the omitted squares explicitly.
    def gamma(z,k,W):
        X=split(z,d,k,1)
        R=W@X
        idx,sign=index(d,k,1)
        v=np.zeros(len(z)+1,complex)
        np.add.at(v,idx,sign*R)
        return v[:-1]
    extra=sum(sq(gamma(z,k,b@adj(a))-(2/3 if i==j else 0)*z)
              for z,k in states for i,a in enumerate(G) for j,b in enumerate(G))/(2*len(states))
    assert abs(gap-loss-extra)<1e-10
    return abs(gap-loss-extra)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    rng=np.random.default_rng(15756)
    errors=[test(sample(rng,k),s) for k in [(1,1,2),(1,2,2),(2,2,2),(1,2,3)]
            for _ in range(3) for s in (1,2,3)]
    print('mixtures with unequal individual cross terms',len(errors),'errors below 1e-10')
