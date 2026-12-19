"""Independent cell, three-atom mixture and secant calculations."""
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
    n,a,_,v,c,_=terms(Q(53,100))
    assert a*v>n*c
    def f(p):
        n,_,_,v,_,_=terms(p)
        assert v>0
        return n/v
    return f


from itertools import combinations
from functools import cache

def boxes():
    # Direct translated power coefficients, scaled by 6 and 2.
    n=512
    def raw(i,j):
        # y=i/n; p=j/n. Multiply the difference by 625 n^4.
        return 6*n*(i*i*(23*n+2*j)-25*(2*i-n)*j*j)-25*(i-n)*(25*j+23*i)*j*(n-j)
    def cubic(a,b,c,d):
        return (6*a,-11*a+18*b-9*c+2*d,6*a-15*b+12*c-3*d,-a+3*b-3*c+d)
    def quad(a,b,c):
        return (2*a,4*b-c-3*a,a+c-2*b)
    worst=10**30
    for i in range(3*n,10*n,16):
        for j in range(n):
            f=[cubic(*(raw(i+16*k,j+h) for h in range(4))) for k in range(3)]
            a=[v for terms in zip(*f) for v in quad(*terms)]
            worst=min(worst,a[0]+sum(min(t,0) for t in a[1:]))
    assert worst>0,worst
    return worst

@cache
def prices(n,g):
    # Keep the largest gain for each (occupation, price).
    points={}
    b=40-n
    for w in range(2*b+1):
        for u in range(w%2,min(32-w,2*n-32+w)+1,2):
            j=(32-w-u)//2
            p=Q(comb(n,j),comb(40,16)) if u==0 and w in (0,2,2*b) else Q(0)
            points[w,p]=max(j*(n-u-j+1),points.get((w,p),-1))
    R=upper(g*(2*b*n)/40)
    A=Q(4*b,5)-R
    B=Q(4*b,5)+R
    C=Q(127,500)**2
    rows=[(Q(w),p,k) for (w,p),k in points.items()]
    best=-1
    for w,p,k in rows:
        if A<=w<=B and p<=C:best=max(best,k)
    for (w,p,k),(y,q,l) in combinations(rows,2):
        for x,z,v in ((w,y,A),(w,y,B),(p,q,C)):
            if x==z:continue
            t=(v-x)/(z-x)
            if 0<=t<=1 and A<=w+t*(y-w)<=B and p+t*(q-p)<=C:
                best=max(best,k+t*(l-k))
    for (w,p,k),(y,q,l),(z,r,h) in combinations(rows,3):
        det=(y-w)*(r-p)-(z-w)*(q-p)
        if not det:continue
        for end in (A,B):
            t=((end-w)*(r-p)-(z-w)*(C-p))/det
            u=((y-w)*(C-p)-(end-w)*(q-p))/det
            if min(t,u,1-t-u)>=0:best=max(best,k+t*(l-k)+u*(h-k))
    assert best>0
    return best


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


def estimate(d,g):
    d,g=map(lambda v:Q(int(v.numerator),int(v.denominator)),(d,g))
    f=tangent(40,d)
    S=[0]
    for j in range(1,40):
        p=Q(2,5)+upper(g*(40-j)/(80*j))
        a=f(p) if p<=Q(53,100) else Q(6,25)/(d-1)
        y=upper(j*j*a)
        if j>=33:y=min(y,upper(prices(j,g)/d))
        S.append(int(y*D))
    S.append(int(upper((360+40*(Q(127,500)**2-Q(237,500)))/d)*D))
    v=cost(S)
    assert v<1
    return ceil(v*10**10)


@cache
def spectrum(d,x,g):
    d,x,g=map(lambda v:Q(int(v.numerator),int(v.denominator)),(d,x,g))
    assert 3<=x<d<=10 and 0<g<=1
    weights={}
    for i in range(1,17):
        a=b=Q(0)
        mult=Q(1)
        for j in range(i,16):
            a+=mult
            b+=mult*Q(31-2*j,j)
            mult*=1-Q(2*j+2,j*(25+j))
        weights[i]=(a,b)
    count=pieces=0
    s=496//x
    while s>1:
        e=6*((x-1)+(d-1)*(s-1))/(25*(d-1)*(x-1))
        start=Q(4*s,5)+upper(g*(2*s*e-Q(s*s,20)))
        base=d+x*(s-1)
        W=min(32*e,2*s-2+Q(192*s,25)/(base-s))
        least=(d+(s-1)*x)/(20*d)
        def check(low,high=None):
            bound=start
            ratio=base
            for i in range(1,17):
                a,b=weights[i]
                y=min(bound*(a+b*e)/(ratio*i),Q(32-2*i,i)*e)
                if i==1 and high is not None:
                    y=min(y,start-least+upper(W*W*high/(4*base)))
                bound=Q(ceil(y*D),D)*i
                k=i*(25+i)
                value=((ratio-1+(low if i==1 else 0))*i-bound)*(25+i)/(k-2*i-2)
                ratio=Q((D*value.numerator)//value.denominator,D)
                if ratio<=0:return False
            return True
        if check(0):pieces+=1
        else:
            assert check(16)
            pieces+=1
            def split(a,b):
                if check(a,b):return 1
                assert b-a>Q(1,10**8)
                h=(b-a)/3
                return sum(split(a+k*h,a+(k+1)*h) for k in (2,1,0))
            pieces+=split(Q(0),Q(16))
        count+=1
        s-=1
    return count,pieces
