"""Complex exterior-algebra tests of the weighted orbital identity."""
import numpy as np
from checkmaps56 import basis,remove,star,reduced,prodw,add,power,sample
from itertools import product

def adj(T):return T.conj().T
def norm2(x):return np.vdot(x,x).real
def tr(x):return np.trace(x).real
def eq(x,y):assert np.allclose(x,y,atol=2e-9,rtol=1e-9),(x,y)
def unit(x):
    g=sum(abs(v)**2 for v in x.values())**.5
    return {i:v/g for i,v in x.items()}
def one(n,x):
    return [remove(1<<a,x)for a in range(n)]
def stack(n,p,rows):
    return np.array([[r.get(x,0)for x in basis(n,p)]for r in rows],complex)
def pair(g,z):
    x={}
    for i,v in g.items():x=add(x,remove(i,z),v.conjugate())
    return x
def lift(n,B,p,z):
    a=one(n,z)
    v={}
    for i,j in product(range(n),repeat=2):
        v=add(v,prodw({1<<i:1},a[j]),B[i,j])
    return v
def sample_test(n,states,rng):
    U=sum(reduced(n,2,p,z) for p,z in states)/len(states)
    I=np.eye(n)
    eq(sum(reduced(n,1,p,z)for p,z in states)/len(states),I/3)
    vals,Q=np.linalg.eigh(U)
    indices=[-1,-2,-3,0,2]
    y=vals[indices]
    forms=[dict(zip(basis(n,2),Q[:,i]))for i in indices]
    matrices=[stack(n,1,one(n,g))for g in forms]
    densities=[g@adj(g) for g in matrices]
    w=rng.uniform(.03,1.5,len(y))
    P=sum(u*v*d for u,v,d in zip(y,w,densities))
    E=sum(v*d for v,d in zip(w,densities))
    z0=(w*w)@(y+1/9)
    def lists(p,z):
        if p==0:return np.zeros((n,n),complex),0.
        X=stack(n,p-1,one(n,z))
        M=np.zeros_like(X)
        for g,v in zip(forms,w):
            r=pair(g,z)
            M+=v*stack(n,p-1,[prodw(a,r)for a in one(n,g)])
        return M@adj(X),norm2(M)
    def evaluate(p,z):
        R=0.
        for i,j in product(range(len(w)),repeat=2):
            a=matrices[j]@adj(matrices[i])
            b=add(lift(n,a,p,z),z,-2/3 if i==j else 0)
            R+=w[i]*w[j]*sum(abs(v)**2 for v in b.values())/2
        Y,V=lists(p,z)
        H,W=lists(n-p,star(n,z))
        return Y,H,(V+W)/2,R
    C,D,N,R=[sum(lst)/len(states)for lst in zip(*(evaluate(p,z)for p,z in states))]
    eq(C,P);eq(D,P+E/3)
    eq(N+R,z0+tr(P@E+E@E/6))
    assert R>1e-7 and N>=1.5*norm2(P)+.75*norm2(P+E/3)-1.e-8
    bound=sum(w[i]*w[j]*(9*y[i]*y[j]/4-(y[i]+y[j])/4-1/12)*tr(densities[i]@densities[j]) for i,j in product(range(len(w)),repeat=2))
    eq(bound,1.5*norm2(P)+.75*norm2(P+E/3)-tr(P@E+E@E/6))
    assert bound<=z0-R+1.e-8
    # The diagonal term uses squared weights. This alteration must fail.
    assert abs(w@(y+1/9)-z0)>1e-7
    assert norm2(D-P)>1e-6
    # Check a nonconstant set of modes in the weighted corollary.
    high=[i for i in range(len(y)) if y[i]>1/3+1e-8]
    for j in range(4):
        v=rng.random(len(y))
        w0=sum(v[i]*densities[i]for i in high)
        assert norm2(w0)<=sum(4*v[i]**2/(9*(y[i]-1/3)) for i in high)+1e-8
    return max(y),len(high)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    rng=np.random.default_rng(6633)
    counts=[]
    for n in [6,8,10]:
        for p in range(2,n,2):
            for state in [sample(n,p),power(n//2,p//2),add(power(n//2,p//2),sample(n,p),.017j)]:
                a=unit(state)
                counts.append(sample_test(n,[(p,a),(n-p,star(n,a)),(0,{0:1})],rng))
    for p in (2,4):
        for q in (2,4):
            n=12
            a=unit(prodw(power(3,p//2),{x<<6:v for x,v in power(3,q//2).items()}))
            counts.append(sample_test(n,[(p+q,a),(n-p-q,star(n,a)),(0,{0:1})],rng))
    assert any(s>=2 for t,s in counts)
    print('tests, multiple modes above 1/3, largest eigenvalue',len(counts),sum(s>=2 for t,s in counts),max(t for t,s in counts))
