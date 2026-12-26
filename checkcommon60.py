"""Direct tests of the common primitive identity. Requires NumPy."""
from checkmaps56 import basis,star,remove,reduced,matrix,mult,step
from checkprimitive80 import prodw,mass
from itertools import permutations
from math import comb
import numpy as np

def adj(x):return x.conj().T
def norm2(x):return np.vdot(x,x).real
def close(x,y):assert np.allclose(x,y,atol=2e-9,rtol=1e-10)
def samples(blocks):
    rng=np.random.default_rng(2760)
    out=[{0:1} for _ in range(3)]
    off=0
    for parts in blocks:
        m=sum(parts)
        # Each block has a different complex pairing form in the orbital basis.
        J=rng.normal(size=(2*m,2*m))+1j*rng.normal(size=(2*m,2*m))
        Q=np.linalg.qr(J)[0]
        omega={}
        for j in range(m):
            u,v=[{1<<(off+i):z for i,z in enumerate(Q[:,l])}for l in (2*j,2*j+1)]
            for k,z in prodw(u,v).items():omega[k]=omega.get(k,0)+z
        for i,q in enumerate(parts):
            for _ in range(q):out[i]=prodw(out[i],omega)
        off+=2*m
    for i,T in enumerate(out):
        d=np.sqrt(mass(T))
        out[i]={k:z/d for k,z in T.items()}
    top=prodw(prodw(out[0],out[1]),out[2])[(1<<off)-1]
    out[0]={k:z*(abs(top)/top) for k,z in out[0].items()}
    return out,abs(top)

def check(blocks,perm):
    forms,h=samples(blocks)
    forms=[forms[i]for i in perm]
    deg=[next(iter(x)).bit_count()for x in forms]
    n=sum(deg)
    I,J,K=[np.eye(comb(n,i))for i in (1,2,3)]
    def up2(X):return step(n,2,2,X)
    def gamma(X):return up2(step(n,1,1,X))/2
    r,B,F=[[reduced(n,j,p,x)for x,p in zip(forms,deg)]for j in range(1,4)]
    close(sum(r),I)
    U=sum(B)/3;L=up2(U)
    alpha=[(n-2-p)/(n-4) for p in deg]
    t=[1/(3*z)for z in alpha]
    A=[]
    for i,p in enumerate(deg):
        P=F[i]-(1-alpha[i])*(up2(B[i])-(p-1)/(n-3)*gamma(r[i]))
        P-=K*np.trace(P)/len(K)
        close(step(n,3,3,P,True),0)
        A.append(P)
    T=sum(a*b for a,b in zip(t,A))
    theta=norm2(T)
    if len(blocks)==1:close(theta,0)
    else:assert theta>1.e-6
    lhs=rhs=total=0
    for i,(X,p) in enumerate(zip(forms,deg)):
        s,z=[j for j in range(3) if j!=i]
        Y,Z=forms[s],forms[z]
        dual=star(n,prodw(Y,Z))
        close([dual.get(k,0)for k in basis(n,p)],[h*X.get(k,0)for k in basis(n,p)])
        x,y=[(.219,.152),(.221,.140),(.220,.127)][i]
        c=t[i]/y
        def term(Y,Z):
            return matrix(n,2,p+2,lambda u:star(n,prodw(remove(u,Y),Z)))
        W=mult(n,3,p,X)
        E=(term(Y,Z)+term(Z,Y))/(2*h)-mult(n,2,p,X)@(x*J+y*U)
        D=adj(W)@W;total+=D
        close(D,K-gamma(r[i])+up2(B[i])-F[i])
        close(adj(W)@step(n,p+2,2,E),F[s]+F[z]+D@((.5-3*x)*K-y*L))
        C=step(n,p+3,3,W@T,True)
        C2=step(n,p+2,2,C,True)/2
        ell=n-4-p
        assert norm2(C)<=ell*norm2(W@T)+2*norm2(C2)/(ell+1)+1e-8
        m=(norm2(B[i])*comb(p+1,3))**.5
        assert norm2(C2)<=3*m*theta+1.e-8
        lhs+=c*np.vdot(T,A[s]+A[z]+(3*x-.5)*A[i]).real
        rhs+=c*np.vdot(C,E).real
    close(total,3*L-sum(F))
    Q=sum((p-n/3)*(a-I*p/n)for p,a in zip(deg,r))/(3*(n-3))
    u=np.vdot(T,L@L).real
    v=np.vdot(T,gamma(Q)@L).real
    gain=np.vdot(T,T@L).real
    close(rhs,lhs+gain-u+v)
    if len(blocks)>1:assert gain>1.e-7
    return np.array([u,v,gain])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    results=[]
    for blocks in [[(1,2,3)],[(0,1,2),(1,1,1)],[(1,0,0),(0,2,3)]]:
        for perm in permutations(range(3)):
            results.append(check(blocks,perm))
    assert min(np.max(np.abs(results),axis=0))>1.e-6
    print('complex tests',len(results),'nonzero terms',np.sum(np.abs(results)>1.e-7,axis=0))
