"""Independent endpoint, two-point mixture and secant calculations."""
from fractions import Fraction as Q
from math import comb,ceil,isqrt
D=2**42


def upper(v):
    a=isqrt((D**2*v.numerator)//v.denominator)
    assert 0<=a and a*a<=D**2*v<(a+1)**2
    return Q(a+1,D)


def tangent(m,d):
    # p = u/(1+u); evaluate the numerator of minus the second derivative.
    def terms(p):
        t=1-Q(2,m-15)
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


def prices(m,n,eta):
    # Enumerate active primitive degrees and all vertices of the
    # probability simplex truncated by the overlap inequality.
    points={}
    for w in range(2*(m-n)+1):
        for primitive in range(w%2,min(32-w,2*n-32+w)+1,2):
            j=(32-w-primitive)//2
            p=Q(comb(n,j),comb(m,16)) if not primitive and w in (0,2,2*(m-n)) else Q(0)
            a=j*(n-primitive-j+1)
            points[p]=max(a,points.get(p,-1))
    z=eta**2
    value=max(a for p,a in points.items() if p<=z)
    for p,a in points.items():
        for q,b in points.items():
            if p<z<q:value=max(value,(a*(q-z)+b*(z-p))/(q-p))
    return value


def cost(S):
    # Integer grid of spacing 1/D; choose the furthest maximizing secant.
    m=len(S)-1
    for i in range(m-1,0,-1):S[i]=min(S[i],S[i+1])
    i=0
    value=Q(0)
    while i<m:
        rise=-1
        run=1
        for j in range(i+1,m+1):
            if (S[j]-S[i])*run>=rise*(j-i):
                rise=S[j]-S[i]
                run=j-i
        assert rise>=0
        if i>0:assert prev*run>=rise*length
        assert all(rise*k>=run*(S[i+k]-S[i]) for k in range(1,run+1))
        prev,length=rise,run
        value+=Q(rise*rise,run)
        i+=run
    return value/(D*D)


def estimate(m,r,d,g,eta):
    assert r in (6,7) and 0<g<=1
    f=tangent(m,d)
    S=[0]
    for j in range(1,m):
        upper_p=min(Q(16,j),Q(16,m)+upper(g*(m-j)/(2*m*j)))
        a=f(upper_p) if upper_p<=Q(12,25) else 1/(4*(d-1))
        y=upper(j*j*a)
        if m-j<=10:y=min(y,upper(prices(m,j,eta)/d))
        S.append(int(y*D))
    gap=0
    if r==7:
        assert 41<=m<=45 and eta==Q(49,200)
        gap=Q(9,20)
    z=15*(m-16)+m*(eta**2-gap)
    S.append(int(upper(z/d)*D))
    v=cost(S)
    assert v<1
    return ceil(v*10**9)


def spectrum(m,d,x,g):
    d,x,g=map(Q,(d,x,g))
    assert 1<x<d<=11
    weights={}
    for i in range(1,17):
        a=b=Q(0)
        mult=Q(1)
        for j in range(i,16):
            a+=mult
            b+=mult*Q(31-2*j,j)
            mult*=1-Q(2*j+2,j*(m-15+j))
        weights[i]=(a,b)
    count=0
    s=2
    while s*x<=496:
        e=((x-1)+(d-1)*(s-1))/(4*(d-1)*(x-1))
        bound=Q(32*s,m)+upper(g*(2*s*e-Q(2*s*s,m)))
        ratio=d+x*(s-1)
        for i in range(1,17):
            a,b=weights[i]
            # Round the occupation contribution up separately.
            y=min(bound*(a+b*e)/(ratio*i),Q(32-2*i,i)*e)
            bound=Q(ceil(y*D),D)*i
            k=i*(m-15+i)
            value=((ratio-1)*i-bound)*(m-15+i)/(k-2*i-2)
            ratio=Q((D*value.numerator)//value.denominator,D)
            assert 0<ratio<=value
        s+=1
        count+=1
    return count
