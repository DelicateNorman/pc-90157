"""Direct tests of the scalar subtraction on complex exterior powers."""
from checkmaps56 import basis,step
from math import comb
import numpy as np

def adj(a):return a.conj().T
def square(a):return np.vdot(a,a).real
def close(x,y):assert np.allclose(x,y,atol=2e-9,rtol=2e-10)
def trial(n,rng):
    p=basis(n,2);q=basis(n,3)
    T=np.zeros((len(p)*n,len(q)))
    for j,x in enumerate(q):
        for k in range(n):
            if x>>k&1:
                T[p.index(x-(1<<k))*n+k,j]=(-1)**(x%(1<<k)).bit_count()
    close(T.T@T,3*np.eye(len(q)))
    def sample(d):return rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    a=sample(len(q))
    A=(a+adj(a))*np.array([[x&y==0 for x in q]for y in q])
    Y=T@A@T.T
    close(step(n,3,3,A,True),0)
    close(np.einsum('aibi->ab',Y.reshape(len(p),n,len(p),n)),0)
    close(square(Y),9*square(A))
    g=np.linalg.qr(sample(len(p)))[0]
    y=rng.uniform(0,7,len(p))
    B=(g*y)@adj(g)
    C=B-.11*np.eye(len(p))
    U=step(n,2,2,B)
    W=np.kron(C,np.eye(n))
    D=W@(np.eye(len(W))-T@T.T)@W
    Z=square(step(n,2,2,C@C,True))
    close(square(D),Z)
    E=D-np.kron(C@C,np.eye(n))*(2/n)
    close(np.einsum('aibi->ab',E.reshape(len(p),n,len(p),n)),0)
    close(square(E),Z-4/n*np.sum((y-.11)**4))
    lhs=np.vdot(A,U@U)
    close(lhs,-np.vdot(Y,E))
    assert abs(lhs)>1e-7
    V=np.sum((y-.11)**2)
    R=np.dot((y-.11)**2,7-y)
    bound=Z-4/n*((12*6.89-36)*V-12*R)
    assert square(E)<=bound+1e-8 and abs(lhs)**2<=9*square(A)*square(E)
    # A nonprimitive test detects the missing scalar term.
    assert abs(np.vdot(T@T.T,D-E))>1
    return 1

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    rng=np.random.default_rng(64032)
    print('primitive and nonprimitive controls',sum(trial(n,rng)for n in (6,7,8,9,10)for _ in range(5)))
