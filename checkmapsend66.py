"""Exterior-coordinate tests of the unequal-slot projection, with NumPy."""
import numpy as np
from checkmaps56 import matrix,basis,remove,prodw,star,step,mult,sample,power,reduced,mass
from math import comb as C, factorial, sqrt
from verifyfour66 import factors
from itertools import combinations

def eq(A,B):
    assert np.max(np.abs(A-B))<1.e-8*max(1.,np.max(np.abs(B)))
def sq(A):return np.vdot(A,A).real
def unit(x):return {k:v/sqrt(mass(x))for k,v in x.items()}
def signed(s,t):return (-1)**sum((s>>(b+1)).bit_count()for b in range(t.bit_length())if t>>b&1)
def lift(n,p,j,h,Z):
    for k in range(j,h):Z=step(n,k+p,k,Z)/(1+k-j)
    return Z

def trial(a,b,p,paired):
    n=a+b+p
    choose=lambda w:unit(power(n//2,w//2) if paired else dict(list(sample(n,w).items())[::(7 if n>10 else 2)]))
    X,Y=map(choose,(a,b))
    A=star(n,prodw(X,Y))
    F=mass(A);Z=unit(A)
    M={}
    for h in range(5):
        for i in range(h+1):
            def apply(I):
                v={}
                for bits in combinations([k for k in range(n)if I>>k&1],i):
                    j=sum(1<<k for k in bits)
                    s=signed(j,I-j)
                    for x,y in prodw(remove(j,X),remove(I-j,Y)).items():
                        v[x]=v.get(x,0)+s*y
                return star(n,v)
            M[i,h-i]=(-1)**h*matrix(n,h,p+h,apply)/sqrt(F)
            if h:
                if i:
                    eq(step(n,p+h-1,h-1,M[i-1,h-i]),
                       (-1)**(h-i)*i*M[i,h-i]+(-1)**(i-1)*(h-i+1)*M[i-1,h-i+1])
    V=[]
    P=[]
    for h in range(5):
        if h:
            eq(step(n,p+h,h,M[h,0],True),(a-h+1)*M[h-1,0])
            eq(step(n,p+h,h,M[0,h],True),(b-h+1)*M[0,h-1])
        v=M[h,0].copy();w=M[0,h].copy()
        for j in range(h):
            up=lift(n,p,j,h,V[j])
            v-=up*(C(a-j,h-j)/C(a+b-2*j,h-j))
            w-=up*((-1)**j*C(b-j,h-j)/C(a+b-2*j,h-j))
        eq(v,(-1)**h*w)
        if h:eq(step(n,p+h,h,v,True),0)
        V.append(v)
        if paired:
            L=mult(n,h,p,Z)
            eq(L.conj().T@M[h,0],reduced(n,h,a,X))
            eq(L.conj().T@M[0,h],reduced(n,h,b,Y))
    u,tau,k,v,T,N,sig=map(float,factors(a,b))
    B=v*M[2,0]+(1-v)*M[0,2]
    L=lift(n,p,2,4,B)
    D=u*M[4,0]+(1-u)*M[0,4]
    eq(D,V[4]+tau*L+sig*mult(n,4,p,Z))
    eq(sq(B),T*T/N+(a+b-2)*k*k*sq(V[1])+sq(V[2]))
    if not paired and a!=b:assert sq(D-V[4]-tau*L)>1.e-5
    # Transfer inversion from split densities, independent of the map construction.
    traces=[np.vdot(reduced(n,h,a,X),reduced(n,h,b,Y)).real for h in range(min(a,b)+1)]
    for h in range(5):
        S=sum((-1)**l*C(a-l,h)*z for l,z in enumerate(traces))
        eq(S,F*sq(M[h,0]))
        P.append((S-sum(C(a-j,h-j)*C(a+b-h-j,b-j)*P[j] for j in range(h)))/C(a+b-2*h,b-h))
        eq(P[h]*C(a+b-2*h,b-h),F*sq(V[h]))
    return a,b,p,paired

def square(n,p,rng):
    r=rng.random(n//2);r/=np.linalg.norm(r)
    g={3<<(2*j):x for j,x in enumerate(r)}
    P=prodw(g,g)
    G=matrix(n,1,1,lambda x:remove(x,g)).T
    two=basis(n,2)
    t=np.array([g.get(x,0)for x in two])
    uv=np.array(list(combinations(range(n),2)))
    i,j=uv.T
    T=G[np.ix_(i,i)]*G[np.ix_(j,j)]-G[np.ix_(i,j)]*G[np.ix_(j,i)]
    split=matrix(n,2,2,lambda x:remove(x,P))
    eq(split,2*(np.outer(t,t)-T))
    eq(t@T@t,np.sum(r**4))
    assert np.linalg.norm(T@t-(t@T@t)*t)**2<=max(r*r)*(max(r*r)-2/n)+1e-10
    H=rng.standard_normal((C(n,p+2),len(two)))+1j*rng.standard_normal((C(n,p+2),len(two)))
    lift4=lift(n,p,2,4,H)
    test=lift4@np.array([P.get(x,0) for x in basis(n,4)])
    z=np.zeros_like(test)
    for j,I in enumerate(two):
        z+=prod_vec(n,p+2,remove(I,P),H[:,j])
    eq(test,z)
def prod_vec(n,r,a,y):
    z=prodw(a,dict(zip(basis(n,r),y)))
    return np.array([z.get(I,0) for I in basis(n,r+2)])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    rng=np.random.default_rng(6617)
    for a,b,p in [(4,4,2),(4,6,2),(6,4,2)]:
        for paired in (True,False):print(trial(a,b,p,paired),flush=True)
    for n in (8,10):
        for k in range(5):square(n,2,rng)
    print('square and lift tests',10)
