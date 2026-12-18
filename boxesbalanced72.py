"""Exact rational enclosures of the joint square/cube test."""
from fractions import Fraction as Q
from math import isqrt,comb as C
from functools import lru_cache
from verifybalanced72 import G,bands,a

def root(y,up=True):
    assert y>=0
    r=10**9
    return Q(isqrt((y.numerator*r*r)//y.denominator)+int(up),r)

g=Q(1,36)
j0,j1=1-g,1-2*g
h2,h4,h6=Q(26,3),Q(161,18),Q(55,6)
tau,r,s=Q(21,86),Q(19,78),Q(C(22,4),C(44,4))
c2,c4,c6=[Q(C(24,t),C(48,t)) for t in [2,4,6]]
f2,f4,f6,f46,fa=map(root,[h2,h4,h6,h4*h6,Q(25,3)])
c=lambda x:(276-x)/(1128-x-a)

@lru_cache(None)
def setup(l,u):
    e=G(l)
    assert g<G(u)<=e<2*g
    o=root(g*(e-g))
    j=root(2)*(24*e-2*a)
    z=root(Q(1048,100)-l+a)*o
    b,B=l+a,u+a
    v=u/B-c(u)
    s4=c4+6*tau*(c(l)-c2)+2*tau*v*j0
    s6=c6+15*s*(c(l)-c2)+3*s*v*j1
    assert min(v,s4,s6)>0
    y=5+3*r*f6*(j1+2*o)
    E4=2*j0*y*y+36*r*r*e*e*435+24*y*r*e*o*f6
    E6=6*j0*j1
    return e,o,j,z,b,B,v,s4,s6,E4+4*E6
def box(l,u,d,D):
    e,o,j,z,b,B,v,s4,s6,base=setup(l,u)
    B2=B+a-2*g
    B3=B+2*a-6*g
    a2=l-a-2*e
    a3=l-2*a-6*e
    R=l*a2+d*d-D*j
    R6=a3*R+a2*d*d-2*(u-a-2*g)*D*j-(fa*j+4*z)**2/4
    F=min(B*h4,B*B2+D*D+3*D*j+2*j*j)
    F6=min(h6*F,B3*F+B2*(D*D+4*D*j+3*j*j)+h2*(D+2*j)*(D+3*j)+f2*z*(8*D+18*j)+12*z*z)
    L=b*(b+a-2*e)+d*d-3*D*j
    L6=(L/B+1-28*e)*L
    assert min(L,L6,R,R6)>0
    q2=min(root(max(Q(0),h4-L/B)),(f2*(D+2*j)+2*z)/root(L,False))
    q6=min(root(max(Q(0),h4*h6-L6/B)),(B3*(f2*(D+2*j)+2*z)+h4*f2*(D+3*j)+6*h4*z)/root(L6,False))
    X,Y=root(F),root(F6)
    T=5*(R/X-s4*X-2*tau*v*q2*z)+R6/Y-s6*Y-6*s*v*q6*z
    E=(10*tau*(j0*q2+f4*o)+3*s*(j1*q6+2*f46*o))**2+378*e**2*(10*tau+6*s*f6)**2
    return T,base,E
def cover(entry):
    lo,hi,L,h,initial,parts,mx,rcode=entry
    aims=set((Q(prop,100),Q(z,1000)) for w,delta,prop,z,*_ in parts if prop)
    if not aims:return 0
    def rec(l,u,d,D,dep):
        T,A,B=box(l,u,d,D)
        if T>0 and all(T*T>=z*(A+B/p) for p,z in aims):return 1
        assert dep<25,(l,u,d,D)
        if 6*(u-l)>D-d:
            t=(l+u)/2
            return rec(l,t,d,D,dep+1)+rec(t,u,d,D,dep+1)
        t=(d+D)/2
        return rec(l,u,d,t,dep+1)+rec(l,u,t,D,dep+1)
    return rec(Q(lo,1000),Q(hi,1000),Q(0),Q(5),0)
if __name__=='__main__':
    n=0
    for i,v in enumerate(bands):
        k=cover(v)
        n+=k
        if k:print(i,v[0],k,flush=True)
    print("total terminal boxes",n)
