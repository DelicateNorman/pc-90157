"""Independent transfer-coordinate comparison at 74 orbitals."""
from pathlib import Path
from math import prod,comb as C
from functools import cache
from fractions import Fraction as Q
from replayunequal32 import R,Sum,test_signs,excess,alternate
from replayprofile14 import upper,D,tangent,cost
from replayexcess14 import spectrum
from math import ceil
K={37:277}
loss={37:413}


def profiles(m,d,g):
    assert m==37
    f=tangent(m,d)
    S=[0]
    for i in range(1,m):
        a=Q(16,m)+upper(g*(m-i)/(2*m*i))
        threshold=f(a) if a<=Q(13,25) else Q(21,88)/(d-1)
        S.append(int(upper(i*i*threshold)*D))
    S.append(int(D*upper((15*21+37*(Q(277,1000)**2-Q(413,1000)))/d)))
    S[34]=min(S[34],int(D*upper((285+Q(111*277**2,10**6))/d)))
    for n in range(26,34):
        b=m-n
        # Find the largest adjusted gain over all allowed primitive degrees.
        for a in range(b):
            slope=Q(30-n-2*a,2)
            gain=max(l*(n+1-u-l)-slope*(w-Q(32*b,m))
                     for w in range(2*b+1) for l in range((32-w)//2+1)
                     for u in [32-w-2*l] if l+u<=n)
            value=upper(gain/d+upper(2*g*b*n*slope*slope/(m*d*d)))
            S[n]=min(S[n],int(value*D))
    v=cost(S)
    assert v<1
    return ceil(v*10**10)

def shift(n,d,x,g,t):
    mu=Q(16,n)
    q=n-15
    p=Q(240,n*(n-1))
    a=Q(33,50)
    tag=0
    if g:
        y=d-Q(1,20)
        assert 3<=x<y and t>0
        u=g/(8*(x-1))
        rhs=(t-a*u/(2*(d-p)))
        if rhs>=0 and 8*q*n*(y-1)*rhs**2>=g*((q-1)*n-4*q*(y-1)):
            tag=1
        else:
            assert n==37 and 3>4*a
            tag=2
            f=tangent(n,d)
            m=Q(q-2,q)
            numer=mu*(1-mu)*(mu+m*d)
            den=d*d*(q-2+2*mu)/q-(2*d-1)*mu**2
            sn=(1-2*mu)*(mu+m*d)+mu-mu**2
            sd=2*d*d/q-(4*d-2)*mu
            s=(den*sn-numer*sd)/den**2
            assert s>0 and f(mu)==numer/den
            V=15*(n-16)+n*(Q(K[n],1000)**2-Q(loss[n],1000))
            b=(d/V-f(mu))/s
            def den0(z):return y*y*(m+(1-m)*z)-(2*y-1)*z*z
            for i in range(64):
                l,r=Q(i,64),Q(i+1,64)
                L=min(den0(l),den0(r))
                val=(r+m*d)*(2*d*(m+(1-m)*r)-2*l*l)-m*L
                assert 1/V+r*(1-l)*max(0,val)/L**2<2*s/3
            assert 2*(d-p)*(t+b)>=a*g/(8*(x-1))
            assert (y-p)**2+2*a*(y-p)*(Q(1,30)-b)+a*a*u<=(d-p+a*t)**2
    else:
        y=d
        u=Q(max(16,n-16),n)**2
    for r in (x,y):
        assert (r-p)**2+2*a*(r-p)*(mu-r/q)+a*a*u<=(d-p+a*t)**2
    return int(tag==2)


@cache
def signs(m,r,s,k):
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(43,25)**2
    s,k=[R(int(v.numerator),int(v.denominator)) for v in (s,k)]
    minus=k-R({37:39}[m],1000)
    plus=2*k-minus
    assert 0<minus<plus and k<1
    p=q=h=R(1)
    charges=[]
    for j in range(16-r):
        p*=R(r-j,m-r-j)
        q*=R(16-r-j,m-16+r-j)
        h*=R(m-16-j,16-j)
        assert minus*plus>p*q
        charges.append(h*(p*plus+q*minus+(2 if j else -2)*p*q)/(minus*plus-p*q))
    B=max(charges)
    T=3*s/(2-s)
    assert 1<T<3
    # Complete the square by evaluating at its critical point.
    def high(z):
        a=(T-z)/2
        t=(plus-minus)*a/(2*(1+k))
        return k+a*a-z-t*t-(minus*(a+t)**2+plus*(a-t)**2)/2
    assert m==37
    bound=R({37:3078}[m],10000)
    def cost(y):return (y+R(1,5000))**2/bound
    lam=R(5*m,6*(m-2))*(charges[0]-charges[1])
    common=B-lam
    assert charges[0]==B and lam>0 and common>0
    assert common==charges[1]+R(m-12,5*m)*lam
    assert max(charges[2:])+R(7*m-36,5*m)*lam<common
    def upper(l,h):return common*(1-l*l)+lam*(cost(h)+h*h/10)
    for t in (R(0),cost(k)*25/86,k):
        assert 1-R(11,10)*(k-t)**2-cost(k)-min(cost(k),R(86,25)*t)>R(6,5)*(R({37:413}[m],1000)+(k-t)**2-k*k)
    for j in range(4096):
        u=k+(1-k)*j/4096
        v=u+(1-k)/4096
        if high(u)>=0:
            assert high(u)*upper(u,v)<(T-v)**2*(1-v)**2/2
    return True


def powers():
    from replayshortpower32 import approximate,expression,COEF,positive
    approximate(COEF)
    for m,a in ((37,3078),):
        assert 16*(m-16)*16<169*m
        p=expression(COEF,m)
        p[()]-=R(a-2985,10000)
        assert positive(p)==135751
        print('Newton',m,len(p),135751)


import json,gzip

def validate(r0,m,v,w):
    s,*eta=map(lambda t:R(t,10**9),v)
    j=[r0,16-r0,m-16]
    o=[R(q,m-q) for q in j]
    z=[R(q*(q-1),(m-q)*(m-q-1)) for q in j]
    assert R(1,2)<s<1 and (2*s-1)**2>1-8*prod(o)
    assert s*s>z[0]*z[1]
    assert s*(s*s-z[0]*z[1])>z[2]*(s*(z[0]+z[1])+2*z[0]*z[1])
    for i,q in enumerate(j):
        a=eta[i]
        p=(3*s-(2-s)*a)
        u=4*(2-s)**2
        if i==2:assert signs(m,r0,s,a)
        else:
            assert 0<a<1 and p>0 and a*u>p*p
            assert ((a*u-p*p)/(u-p*p))**2>o[i-1]*o[i-2]
        for b,h in ((q,i),(m-q,i+3)):
            n=m-b
            d=R(*w[h])
            assert 1<d<=R((b+1)*n,m)
            if d==R((b+1)*n,m):continue
            slope=((b+1)*n-m+m*a*a)/d
            # Maximize each occupation parabola on its own interval, by cases.
            x2=b*(1-d/R(b+1))
            y2=R(n,n-1)*(n-d)
            removal=(slope>=4*y2 and slope*y2<n*n)
            if 4*(b+1)**2*x2<=slope*b*b:
                creation=slope*x2<b*b
            else:
                creation=1+slope*R(b,4*(b+1))<=d
            assert removal or creation



@cache
def conditions(m,z,h,e,t,d):
    y=Q(int(d.numerator),int(d.denominator))
    x=Q(e,100)
    g=Q(z,1000)
    assert 3<=x<y<=Q(16*(m-15),m)
    n=shift(m,y,x,g,Q(t,10000))
    if not z:
        excess(m,d,R(e,100))
        return (0,0,0,0)
    return (*spectrum(m,y,x,g),profiles(m,y,g),n)


def replay(record):
    r=7
    m,z,h,e,lower,t,v,w,d,piv,Y=record
    assert m in K and v[-1]==10**6*K[m] and t>0
    assert d>0 and all(type(u) is int for u in [m,r,h,e,lower,t,*v,*Y,d,*piv])
    assert min(h,t,lower)>=0 and len(w)==6 and len(v)==4
    assert all(type(z) is int and z>0 for pair in w for z in pair)
    assert len(piv)==68+min(m,32)+2*r and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    if h:caps[2]=R(16*(m-15)*m-h,m*m)
    stats=conditions(m,z,h,e,t,caps[2])
    edge=R(e,100)
    shift=R(t,10000)
    total=Sum()
    count=pos=blocks=0
    for dim,rows in alternate(r,m,edge,caps,shift,R(lower,1000)):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
        blocks+=dim>0
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values()),(r,m,e,[i for i,v in total.items() if v][:4])
    return pos,blocks,count,len(total),*stats


def cover(data):
    assert {row[0] for row in data}==set(K) and len(data)==11
    prev={}
    for row in data:
        m,g,h,e,a=row[:5]
        assert (g==0)==(m not in prev)==(h==0)
        if g:assert g==prev[m] and g>a>=0
        prev[m]=a
    assert not any(prev.values())


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('six74.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    cover(data)
    powers()
    results=[]
    for row in data:
        results.append(replay(row))
        print(*row[:6],*results[-1])
    print('transfer totals',len(data),list(map(sum,zip(*(r[:6]+r[7:] for r in results)))),max(r[6] for r in results))
