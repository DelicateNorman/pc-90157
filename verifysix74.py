"""The 14/18 split at 74 orbitals. Use Python without -O."""
from fractions import Fraction as K
from math import prod
from pathlib import Path
from functools import cache
import json,gzip
from verifyunequal32 import system,pd,C,cap
from excess14 import counts,direct
from covarbound32 import coeff
from outerbound32 import direction,up,slopes
from shortpower32 import KERNEL,sine,expand,certificate
from math import comb,ceil
Q=K
params={37:(277,413)}

@cache
def overlap(m,sigma):
    k0,offset=277,39
    k,e=Q(k0,1000),Q(offset,1000)
    T=3*sigma/(2-sigma)
    assert 0<e<k<1<T
    prices=[]
    for i in range(1,10):
        p,q,h=[Q(comb(j,i),comb(m-j,i)) for j in [7,9,m-16]]
        det=k*k-e*e-p*q
        assert det>0
        prices.append(h*((k+e)*p+(k-e)*q+(-2 if i==1 else 2)*p*q)/det)
    a,b,c,d=[Q(comb(16,i),comb(m,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    assert slope<0 and 3*(b-2*c+d)+slope/m<(a-b)**2*Q(43,25)**2
    B,D,*tail=prices
    H=Q(6*(m-2),5*m)-1
    J=Q(6*(2*m-6),5*m)-1
    nu=(B-D)/(1+H)
    assert nu>0 and D+nu*H>=max(tail)+J*nu
    def M(y):return (B-nu)*(1-y*y)+nu*(V(m,y)+y*y/10)
    def f(y):
        x=(T-y)/2
        L=k-y+(1-k+e*e/(1+k))*x*x
        return L*M(y)-2*x*x*(1-y)**2
    top=max(max(coeff(f,k+(1-k)*i/8,k+(1-k)*(i+1)/8,4)) for i in range(8))
    assert top<0
    return top

def L(m):
    return Q({37:3078}[m],10000)


def V(m,y):
    return (y+Q(1,5000))**2/L(m)


def slices():
    sine(KERNEL)
    for m in (37,):
        assert Q(16*(m-16),m)<Q(13,4)**2
        p=expand(KERNEL,m)
        n,b=certificate(p)
        assert b>10**9*L(m) and n==135751
        k=Q(277,1000)
        x=k-25*V(m,k)/86
        assert 0<x<k
        for a in (0,x,k):
            assert k*k-a*a+Q(5,6)*(1-Q(11,10)*a*a-V(m,k)-min(V(m,k),Q(86,25)*(k-a)))>Q(413,1000)
        print('marked',m,len(p),n,b)


def shifted(m,d,x,g,t):
    eta,gap=[Q(v,1000) for v in params[m][:2]]
    U=16*(m-15)-m*(1+gap-eta**2)
    mu=Q(16,m);p=Q(240,m*(m-1));a=Q(33,50)
    tau=1-Q(2,m-15)
    u=g/(8*(x-1))
    def D(y,z):return y*y*(tau+(1-tau)*z)-(2*y-1)*z*z
    def N(y,z):return (z+tau*y)*z*(1-z)
    def slope(y,z):
        return (z*(1-z)+(z+tau*y)*(1-2*z)-N(y,z)*(y*y*(1-tau)-2*(2*y-1)*z)/D(y,z))/D(y,z)
    def cost(y,r):return (y-p)**2-2*a*(y-p)*r+a*a*u
    limit=(d-p+a*t)**2
    q=m-15
    y0=d-Q(1,20)
    assert 1<x<y0<d and 0<a<q and 0<p<x and t>0
    assert max(cost(x,x/q-mu),cost(y0,y0/q-mu))<=limit
    # Near d there are two alternatives. Start with centered Cauchy.
    R=up(g*(Q(q-1,4*q)/(y0-1)-Q(1,m))/2)
    if cost(d,-R)<=limit:return 1
    assert m>32
    f=N(d,mu)/D(d,mu)
    s=slope(d,mu)
    assert s>0 and f==direction(m,d,mu)
    b=(d/U-f)/s
    A=2*s/Q(3)-1/U
    assert A>0
    def gaplope(y,z):
        return A*D(y,z)**2+tau*z*(1-z)*D(y,z)-N(y,z)*(2*y*(tau+(1-tau)*z)-2*z*z)
    for i in range(5):
        assert min(coeff(lambda z:coeff(lambda y:gaplope(y,z),y0,d,4)[i],Q(0),Q(1),5))>0
    assert max(cost(d,b),cost(y0,b-Q(1,30)))<=limit and 1-4*a/3>0
    return 2


def bare(z,h):
    m=37
    g=Q(z,1000)
    d=16-Q(240,m)-Q(h,m*m)
    k=Q(277,1000)
    U=16*(m-15)-m*(1+Q(413,1000)-k*k)
    T=[Q(0)]
    for j in range(1,m):
        p=Q(16,m)+up(g*j*(m-j)/(2*m))/j
        w=direction(m,d,p) if p<=Q(13,25) else Q(21,88)/(d-1)
        T.append(up(w)*j)
    T.append(up(U/d))
    T[34]=min(T[34],up((285+111*k*k)/d))
    for b in range(4,12):
        n=m-b
        choices=[(16-j)*(n-15+j) for j in range(b+1)]
        for i in range(b):
            s=Q(choices[i+1]-choices[i],2)
            A=max(x-2*s*j for j,x in enumerate(choices))
            assert A==choices[i]-2*s*i
            T[n]=min(T[n],up((A+32*s*b/m+abs(s)*up(2*g*b*n/m))/d))
    for j in range(m-1,0,-1):T[j]=min(T[j],T[j+1])
    v=slopes(T)
    value=sum(x*x for x in v)
    assert value<1,(z,h,value)
    return ceil(10**10*value)


def parameters(r,k,l,v,w):
    j=(r,k,l)
    m=sum(j)
    assert len(v)==4 and all(type(x) is int for x in v)
    s,*etas=[K(x,10**9) for x in v]
    o=[K(q,m-q) for q in j]
    p=[C(q,2)/C(m-q,2) for q in j]
    assert K(1,2)<s<1 and s*s-s+2*prod(o)>0
    assert s*s>p[0]*p[1] and s**3>s*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    y=3*s/(2-s)
    assert etas[2]==K(params[m][0],1000)
    overlap(m,s)
    for i,e in enumerate(etas[:2]):
        z=(y-e)**2
        assert 0<e<min(1,y) and z<4*e and (4*e-z)**2>o[i-1]*o[i-2]*(4-z)**2
    assert len(w)==6 and all(type(h) is int and h>0 for pair in w for h in pair)
    d=[K(x,y) for x,y in w]
    checks=[cap(m,q,e,h) for q,e,h in zip((*j,*(m-x for x in j)),etas*2,d,strict=True)]
    return d,checks


def records():
    with gzip.open(Path(__file__).with_name("six74.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [r[0] for r in data]==[37]*11
    previous=0
    for i,row in enumerate(data):
        m,z,h,e,a=row[:5]
        assert z==previous and (z==0)==(h==0)==(i==0 or m!=data[i-1][0])
        assert (not z or 0<=a<z)
        previous=a
    assert previous==0


@cache
def estimates(m,z,h,e,t):
    g=K(z,1000)
    d=16-K(240*m+h,m*m)
    x=K(e,100)
    n=shifted(m,d,x,g,K(t,10000))
    return (*counts(m,d,x,g),bare(z,h),int(n==2))


def verify(rec):
    m,z,h,e,a,t,v,w,d,piv,Y=rec
    assert m in params and min(a,h,t,z)>=0 and d>0 and t>0
    assert all(type(x) is int for x in (m,z,h,e,a,t,d,*piv,*Y))
    assert piv==sorted(set(piv)) and 0<=min(piv) and max(piv)<len(Y)
    caps,_=parameters(7,9,m-16,v,w)
    x=K(e,100)
    fee=K(t,10000)
    if h:
        caps[2]=16-K(240*m+h,m*m)
        stats=estimates(m,z,h,e,t)
    else:
        direct(m,caps[2],x,fee)
        stats=(0,0,0,0)
    y=[v if i in piv else d*v for i,v in enumerate(Y)]
    rows,sizes=system(7,m,x,caps,fee,K(a,1000))
    assert len(y)==len(rows)
    pd(y,sizes)
    val={}
    for row,c in zip(rows,y,strict=True):
        for i,z in row.items():val[i]=val.get(i,0)+z*c
    assert len(val)==len(piv) and not any(val.values())
    return len(rows),len(sizes),sum(sizes),len(val),*stats


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=records()
    cover(data)
    slices()
    results=[]
    for row in data:
        results.append(verify(row))
        print(*row[:6],*results[-1])
    print('raw totals',len(data),list(map(sum,zip(*(r[:6]+r[7:] for r in results)))),max(r[6] for r in results))
