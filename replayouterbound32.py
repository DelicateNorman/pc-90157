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
        t=Q(33,35)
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
    for j in range(1,51):
        u=Q(16,50)+upper(Q(g*(50-j),100000*j))
        p=min(u,Q(16,j))
        top=Q(1,4)/(d-1) if p>Q(12,25) else f(p)
        cap=upper(j*j*top)
        if j>=46:
            outside=50-j
            price=Q((335,223,150,102,100)[j-46],100)
            vals=[]
            for i in range(outside+1):
                a=16-i
                paired=Q(a*(j+1-a),j)
                vals.append(paired-1)  # even count, first nonconstant level
                if i in {0,1,outside}:
                    ratio=Q(1)
                    for k in range(1,i+1):ratio*=Q(17-k,50-k+1)
                    for k in range(1,outside-i+1):ratio*=Q(35-k,50-i-k+1)
                    vals.append(paired-price*ratio)
                else:vals.append(paired)
                if i<outside:vals.append(Q((a-1)*(j+1-a),j))
            cap=min(cap,upper(j*(max(vals)+price*Q(81,625))/d))
        S.append(cap)
    hull=[min(S[i:]) for i in range(51)]
    H=[Q(0)]
    while len(H)<51:
        i=len(H)-1
        step=max((hull[k]-H[-1])/(k-i) for k in range(i+1,51))
        H.append(H[-1]+step)
    assert all(a>=b for a,b in zip(H,hull))
    t=[a-b for a,b in zip(H[1:],H)]
    assert t==sorted(t,reverse=True) and t[-1]>=0
    ans=sum(x*x for x in t)
    assert ans<1
    return ceil(10**9*ans)


if __name__=='__main__':
    for g,h in ((700,910),(520,990),(405,1060),(330,1100),(245,1140)):
        print(h,g,estimate(16-Q(12000+h,2500),g))
