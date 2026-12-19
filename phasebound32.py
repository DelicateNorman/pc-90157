"""Rational checks at 96 orbitals. Cutoffs via a joint occupation recurrence."""
from fractions import Fraction as Q
from math import comb,ceil
from pathlib import Path
import json
from outerbound32 import direction,up,slopes
from verifytwelve28 import pd


def counts(d,x,g):
    d,x,g=map(Q,(d,x,g))
    assert 1<x<d<=11
    for s in range(2,int(496/x)+1):
        e=1/(4*(d-1))+(s-1)/(4*(x-1))
        z=Q(2*s,3)+up(2*s*g*(e-Q(s,48)))
        t=d+(s-1)*x
        B=[Q(0)]*17
        b=lambda i:1-Q(2*(i+1),i*(33+i))
        for i in range(15,0,-1):B[i]=1+b(i)*B[i+1]+Q(31-2*i,i)*e
        for i in range(1,17):
            assert t>0 and 0<b(i)<1
            z=min((32-2*i)*e,B[i]*z/t)
            w=(t-1-z/i)/b(i)
            t=Q(int(w*10**10),10**10)
            assert 0<t<=w
    return int(496/x)-1


def seven():
    for h,g,t in [(505,350,23471),(540,235,23343)]:
        d=11-Q(h,2304)
        V=Q(g,2000)
        L=(480+48*Q(600391072,10**9)**2)/d
        x=Q(t,10000)
        assert 0<L/48<256/(256+48*V)
        assert up(L)/3+up(V*(1-L/48))<x
        assert 4*x*x<L and up(L)*x-x*x+(16-d)/15<d


def cosine(t):
    a,b=1,4
    if not t:return 1
    for j in range(2,t+1):a,b=b,8*b-25*a
    return b


def block(row,u,v):
    b,i,A,*B,U=row
    n=48-b
    r=(32-u-v)//2
    N=comb(48,16)
    indices=range(min(r,b-v)+1)
    M=[comb(n-u,r-j)*comb(b-v,j) for j in indices]
    # Multiply the entire congruence by 10^6 * 48^2 * N * 5^(2b).
    scale=48**2*N
    c=U*scale-1000*(A+sum(B))*16**2*N
    data=[]
    for j,w in enumerate(M):
        for k in range(j+1):
            e=0
            if u==v==0:
                e=1000*48**2*w*M[k]*sum(x*cosine(t*(j-k))*5**(2*b-t*(j-k))
                                      for t,x in enumerate(B))
            f=0
            if k==j:
                f+=w*(c-2500*scale*(400*(r-j)*(n-u-r+j+1)+i*i*j*(b-v-j+1)))
                if u==0 and 2*j+v in {0,2,2*b}:
                    f+=1000*A*48**2*w*comb(n,r-j)
            if k==j-1:
                f-=50000*scale*i*M[k]*(r-k)*(b-v-k)
            data.append(e+5**(2*b)*f)
    pd([0]*5+data,[len(M)])
    return len(M)


def price(row):
    b,i,A,*B,U=row
    assert all(type(a) is int for a in row)
    assert 2<=b<=9 and 0<i<20 and A>=0 and len(B)==3 and min(B)>=0 and U>0
    sizes=[block(row,u,v) for u in range(33) for v in range(min(32-u,b)+1) if (u+v)%2==0]
    return len(sizes),sum(sizes)


def prices():
    data=json.loads(Path(__file__).with_name('price48.json').read_text())
    assert len(data)==15
    stats=[price(row) for row in data]
    print('prices, primitive blocks, pivots',len(data),*map(sum,zip(*stats)))
    return data


def bound(h,g,data):
    m=48
    d=16-Q(240*m+h,m*m)
    assert d>10 and 0<g<=1000
    lines=[[(Q(0),Q(0))]]
    for n in range(1,m):
        p=min(Q(16,n),Q(16,m)+up(Q(g*(m-n)*n,2000*m))/n)
        a=1/(4*(d-1)) if p>Q(12,25) else direction(m,d,p)
        lines.append([(n*up(a),Q(0))])
    for b,i,A,*B,U in data:
        y=Q(i,20)
        lines[m-b].append((up(Q(U,10**6)/d)/(1-y),-y/(1-y)))
    lines.append([(Q(0),Q(1))])
    T=up((528-m*(1-Q(16,m)**2))/d)
    points={Q(0),T}
    # Include even crossings between different prefix lengths.
    flat=sum(lines,[])
    for j,(a,s) in enumerate(flat):
        for b,t in flat[:j]:
            if s==t:continue
            x=(b-a)/(s-t)
            if 0<x<T:points.add(x)
    peak=Q(0)
    for x in sorted(points):
        u=[min(a+s*x for a,s in group) for group in lines]
        for j in range(m-1,0,-1):u[j]=min(u[j],u[j+1])
        v=slopes(u)
        assert len(v)==m and v[-1]>=0 and all(a>=b for a,b in zip(v,v[1:]))
        total=Q(0)
        for j,w in enumerate(v,1):
            total+=w
            assert total>=u[j]
        peak=max(peak,sum(w*w for w in v))
    assert peak<1
    return len(points),ceil(10**9*peak)
