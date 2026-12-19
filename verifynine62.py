"""The 14/18 split at 60 and 62 orbitals. Use Python without -O."""
from fractions import Fraction as K
from math import prod
from pathlib import Path
from functools import cache
import json,gzip
from verifyunequal32 import system,pd,C,cap
from excess14 import counts,direct
from covarbound32 import coeff
from outerbound32 import up,slopes
from nearphase62 import slices
from math import comb,ceil
Q=K
params={30:(365,155,45),31:(349,213,42)}

@cache
def overlap(m,sigma):
    k0,_,offset=params[m]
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
    assert B>D>=max(tail)
    def M(y):return D*(1-y*y)+(B-D)*(y*y+Q(7,5)*y)
    def f(y):
        x=(T-y)/2
        L=k-y+(1-k+e*e/(1+k))*x*x
        return L*M(y)-2*x*x*(1-y)**2
    top=max(max(coeff(f,k+(1-k)*i/8,k+(1-k)*(i+1)/8,4)) for i in range(8))
    assert top<0
    return top

def shifted(m,d,x,g,t):
    mu=Q(16,m);p=Q(240,m*(m-1));a=Q(33,50)
    u=g/(8*(x-1))
    def cost(y,r):return (y-p)**2-2*a*(y-p)*r+a*a*u
    limit=(d-p+a*t)**2
    q=m-15
    y0=d-Q(1,20)
    assert 1<x<y0<d and 0<a<q and 0<p<x and t>0
    assert max(cost(x,x/q-mu),cost(y0,y0/q-mu))<=limit
    # Near d use the centered Cauchy estimate.
    R=up(g*(Q(q-1,4*q)/(y0-1)-Q(1,m))/2)
    assert cost(d,-R)<=limit


@cache
def prefixes(m,h):
    assert h=={30:560,31:639}[m]
    k,l=map(lambda v:Q(v,1000),params[m][:2])
    d=16-Q(240,m)-Q(h,m*m)
    S=[i*up(Q(m-16,4*(m-15))/(d-1)) for i in range(m+1)]
    S[m]=up((15*(m-16)+m*(k*k-l))/d)
    for b in range(2,12):
        n=m-b
        p={(30,2):Q(5220,91),(31,2):Q(62),(30,3):Q(29,4)}.get((m,b),0)
        A=max((16-j)*(n-15+j)-min(n,p*Q(comb(n,16-j),comb(m,16))*(j in (0,b-1,b))) for j in range(b+1))
        A=max(A,max((15-j)*(n-15+j) for j in range(b)))
        S[n]=min(S[n],up((A+p*k*k)/d))
    for i in range(m-1,0,-1):S[i]=min(S[i],S[i+1])
    v=slopes(S)
    value=sum(x*x for x in v)
    assert value<1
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
    with gzip.open(Path(__file__).with_name("nine62.jsonl.gz"),"rt") as f:
        return [json.loads(s) for s in f]


def cover(data):
    assert [r[0] for r in data]==[30]*5+[31]*9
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
    shifted(m,d,x,g,K(t,10000))
    return (*counts(m,d,x,g),prefixes(m,h))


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
        stats=(0,0,0)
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
    print('raw totals',len(data),list(map(sum,zip(*(r[:6] for r in results)))),[max(r[6] for r,d in zip(results,data) if d[0]==m) for m in (30,31)])
