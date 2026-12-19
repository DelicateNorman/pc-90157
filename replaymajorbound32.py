"""Check concavity and nonincreasing supporting slopes independently."""
from fractions import Fraction as Q
from math import comb,ceil,isqrt
D=2**42


def upper(v):
    a=isqrt((D**2*v.numerator)//v.denominator)
    assert 0<=a and a*a<=D**2*v<(a+1)**2
    return Q(a+1,D)


def tangent(d):
    # p = u/(1+u); evaluate the numerator of minus the second derivative.
    def terms(p):
        t=Q(17,18)
        A=t*d
        B=d*d*(1-t)
        C=2*d-1
        return (A*p+(1-A)*p**2-p**3,A+2*(1-A)*p-3*p**2,2*(1-A)-6*p,
                d*A+B*p-C*p*p,B-2*C*p,-2*C)
    vals=[]
    for u in range(6):
        n,a,b,v,c,e=terms(Q(u,u+1))
        vals.append((1+u)**5*(-b*v*v+n*e*v+2*c*(a*v-n*c)))
    # Interpolate degree at most five into the ordinary monomial basis.
    coeff=[Q(0)]*6
    for i,y in enumerate(vals):
        L=[y]
        for j in range(6):
            if i!=j:
                L=[(a-j*b)/(i-j) for a,b in zip([0]+L,L+[0])]
        coeff=[x+y for x,y in zip(coeff,L)]
    assert all(c>0 for c in coeff)
    n,a,_,v,c,_=terms(Q(12,25))
    assert a*v>n*c
    def f(p):
        n,_,_,v,_,_=terms(p)
        assert v>0
        return n/v
    return f


def estimate(d,g):
    f=tangent(d)
    S=[Q(0)]
    for j in range(1,52):
        u=Q(16,51)+upper(Q(g*(51-j),102000*j))
        p=min(u,Q(16,j))
        top=Q(1,4)/(d-1) if p>Q(12,25) else f(p)
        cap=upper(j*j*top)
        if j>=47:
            # G_l(w) on w outside orbitals and primitive degree 32-w-2*l.
            G=[]
            for w in range(2*(51-j)+1):
                for l in range(1+(32-w)//2):
                    G.append(Q(l*(j-31+w+l),j))
            G.sort(reverse=True)
            assert G[0]-G[1]==(Q(j-30,j) if j<51 else 1)
            mass=Q(19,51)**2
            for i in range(j+1,52):mass*=Q(i,i-16)
            assert 0<mass<1
            cap=min(cap,upper(j*(mass*G[0]+(1-mass)*G[1])/d))
        S.append(cap)
    hull=[min(S[i:]) for i in range(52)]
    H=[Q(0)]
    while len(H)<52:
        i=len(H)-1
        step=max((hull[k]-H[-1])/(k-i) for k in range(i+1,52))
        H.append(H[-1]+step)
    assert all(a>=b for a,b in zip(H,hull))
    t=[a-b for a,b in zip(H[1:],H)]
    assert t==sorted(t,reverse=True) and t[-1]>=0
    ans=sum(x*x for x in t)
    assert ans<1
    return ceil(10**9*ans)


if __name__=='__main__':
    for g,h in ((550,835),(410,895),(300,940)):
        print(h,g,estimate(16-Q(12240+h,2601),g))
