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
        t=Q(16,17)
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


def small():
    d=Q(26156,2401)
    # Young's inequality on the centered part; allow Delta up to .37.
    s=Q(686232,100000)
    assert d*s*s>495+49*Q(60615163,100000000)**2
    t=Q(17,200)
    V=Q(37,200)
    assert 16*t>V*s
    x=Q(2326,1000)
    assert Q(16,49)*s+(t+V*(1-s*s/49)/t)/2<x
    assert s>2*x and x*(s-x)<(d-1)*Q(16,15)


def gram(row):
    b,i,A,B,U=row
    assert all(type(k) is int for k in row)
    assert 1<b<9 and 0<i<20 and min(A,B)>=0 and U>0
    a,c,y=Q(A,1000),Q(B,1000),Q(i,20)
    shift=Q(U,1000000)-(a+c)*Q(289,2401)
    N=comb(49,16)
    blocks=tests=0
    for r in range(17):
        for v in range(min(32-2*r,b)+1):
            u=32-2*r-v
            n=49-b-u
            l=b-v
            assert n>=r
            J=range(min(r,l)+1)
            M=[comb(n,r-j)*comb(l,j) for j in J]
            H=[[c*p*q/N if r==16 else Q(0) for q in M] for p in M]
            for j in J:
                H[j][j]+=shift*M[j]
                if r-j in (16,15,16-b) and not u:
                    H[j][j]+=a*M[j]*comb(n,r-j)/N
            for k in range(min(r-1,l)+1):
                out=comb(n,r-1-k)*comb(l,k)
                coeff={k:Q(n-r+k+1)}
                if k<l:coeff[k+1]=y*(l-k)
                for p,x in coeff.items():
                    for q,z in coeff.items():H[p][q]-=out*x*z
            while H:
                col=H.pop()
                pivot=col.pop()
                assert pivot>0
                for p,w in enumerate(H):
                    assert w.pop()==col[p]
                    for q,x in enumerate(col):w[q]-=col[p]*x/pivot
                tests+=1
            blocks+=1
    return blocks,tests


def cost(S):
    # Integer grid of spacing 1/D; choose the furthest maximizing secant.
    for i in range(48,0,-1):S[i]=min(S[i],S[i+1])
    i=0
    value=Q(0)
    while i<49:
        rise=-1
        run=1
        for j in range(i+1,50):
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


def estimate(d,g,data):
    f=tangent(d)
    base=[0]
    for j in range(1,49):
        u=Q(16,49)+upper(Q(g*(49-j),98000*j))
        p=min(u,Q(16,j))
        top=Q(1,4)/(d-1) if p>Q(12,25) else f(p)
        base.append(int(upper(j*j*top)*D))
    maximum=int(upper(Q(495*49+289,49)/d)*D)
    lines=[(49-b,i,int(20*D*upper(Q(U,10**6)/d))) for b,i,_,_,U in data]
    limit=Q(99999,100000)
    cells=[(0,maximum)]
    peak=Q(0)
    count=0
    while cells:
        a,b=cells.pop()
        S=base+[b]
        for j,i,t in lines:S[j]=min(S[j],-((i*a-t)//(20-i)))
        v=cost(S)
        if v>=limit:
            k=(a+b)//2
            assert a<k<b
            cells.extend([(a,k),(k,b)])
        else:
            peak=max(peak,v)
            count+=1
    return count,ceil(10**9*peak)
