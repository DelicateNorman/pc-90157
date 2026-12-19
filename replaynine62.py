"""Independent transfer-coordinate comparison at 60 and 62 orbitals."""
from pathlib import Path
from math import prod,comb as C
from functools import cache
from fractions import Fraction as Q
from replayunequal32 import R,Sum,test_signs,excess,alternate
from replayprofile14 import upper,D,cost
from replayexcess14 import spectrum
from math import ceil
from replaynearphase62 import powers
K={30:365,31:349}
loss={30:155,31:213}


@cache
def profiles(m,d):
    target=560 if m==30 else 639
    assert d==Q(16*m*(m-15)-target,m*m)
    S=[int(upper(Q(i*i*(m-16),4*(m-15))/(d-1))*D) for i in range(m+1)]
    k=Q(K[m],1000)
    S[m]=int(D*upper((16*(m-15)-m*(1+Q(loss[m],1000)-k*k))/d))
    for n in range(m-11,m-1):
        b=m-n
        price=Q(0)
        if b==2:price={30:Q(12*30*29,14*13),31:Q(14*31*30,15*14)}[m]
        if m==30 and b==3:price=Q(C(m,16),C(n,14))
        top=Q(0)
        for u in range(min(32,n)+1):
            for l in range(min(n-u,(32-u)//2)+1):
                w=32-u-2*l
                if w>2*b:continue
                p=price*Q(C(n,l),C(m,16)) if u==0 and w in (0,2*b-2,2*b) else Q(0)
                top=max(top,l*(n-u-l+1)-p)
        S[n]=min(S[n],int(D*upper((top+price*k*k)/d)))
    score=cost(S)
    assert score<1
    return ceil(score*10**10)


def shift(n,d,x,g,t):
    mu=Q(16,n)
    q=n-15
    p=Q(240,n*(n-1))
    a=Q(33,50)
    if g:
        y=d-Q(1,20)
        assert 3<=x<y and t>0
        u=g/(8*(x-1))
        rhs=(t-a*u/(2*(d-p)))
        assert rhs>=0 and 8*q*n*(y-1)*rhs**2>=g*((q-1)*n-4*q*(y-1))
    else:
        y=d
        u=Q(max(16,n-16),n)**2
    for r in (x,y):
        assert (r-p)**2+2*a*(r-p)*(mu-r/q)+a*a*u<=(d-p+a*t)**2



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
    minus=k-R({30:45,31:42}[m],1000)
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
    D=max(charges[1:])
    T=3*s/(2-s)
    assert 1<T<3
    # Complete the square by evaluating at its critical point.
    def high(z):
        a=(T-z)/2
        t=(plus-minus)*a/(2*(1+k))
        return k+a*a-z-t*t-(minus*(a+t)**2+plus*(a-t)**2)/2
    def upper(l,h):return D*(1-l*l)+(B-D)*h*(h+R(7,5))
    for j in range(4096):
        u=k+(1-k)*j/4096
        v=u+(1-k)/4096
        if high(u)>=0:
            assert high(u)*upper(u,v)<(T-v)**2*(1-v)**2/2
    return True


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
    shift(m,y,x,g,Q(t,10000))
    if not z:
        excess(m,d,R(e,100))
        return (0,0,0)
    return (*spectrum(m,y,x,g),profiles(m,y))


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
    assert {row[0] for row in data}==set(K) and len(data)==14
    prev={}
    for row in data:
        m,g,h,e,a=row[:5]
        assert (g==0)==(m not in prev)==(h==0)
        if g:assert g==prev[m] and g>a>=0
        prev[m]=a
    assert not any(prev.values())


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('nine62.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    cover(data)
    powers()
    results=[]
    for row in data:
        results.append(replay(row))
        print(*row[:6],*results[-1])
    print('transfer totals',len(data),list(map(sum,zip(*(r[:6] for r in results)))),[max(r[6] for r,d in zip(results,data) if d[0]==m) for m in (30,31)])
