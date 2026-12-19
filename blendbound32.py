"""Two conditional exclusions at m=49. All inequalities are rational."""
from fractions import Fraction as Q
from math import comb,ceil
from pathlib import Path
import json
from outerbound32 import direction,up,slopes
from verifytwelve28 import pd


def seven():
    d=16-Q(240*49+500,49**2)
    L=(544-49*(1-Q(606151630,10**9)**2))/d
    V=Q(3,20)
    x=Q(58,25)
    assert 0<L/49<256/(256+49*V)
    assert Q(16,49)*up(L)+up(V*(1-L/49))<x
    assert 4*x*x<L and up(L)*x-x*x+(16-d)/15<d


def block(row,u,v):
    b,i,A,B,U=row
    n=49-b
    r=(32-u-v)//2
    N=comb(49,16)
    indices=range(min(r,b-v)+1)
    M=[comb(n-u,r-j)*comb(b-v,j) for j in indices]
    # Multiply the entire congruence by 10^6 * 49^2 * N.
    scale=49**2*N
    c=U*scale-1000*(A+B)*17**2*N
    data=[]
    for j,w in enumerate(M):
        for k in range(j+1):
            e=1000*B*49**2*w*M[k] if u==v==0 else 0
            if k==j:
                e+=w*(c-2500*scale*(400*(r-j)*(n-u-r+j+1)+i*i*j*(b-v-j+1)))
                if u==0 and 2*j+v in {0,2,2*b}:
                    e+=1000*A*49**2*w*comb(n,r-j)
            if k==j-1:
                e-=50000*scale*i*M[k]*(r-k)*(b-v-k)
            data.append(e)
    pd([0]*5+data,[len(M)])
    return len(M)


def price(row):
    b,i,A,B,U=row
    assert all(type(a) is int for a in row)
    assert 2<=b<=8 and 0<i<20 and A>=0 and B>=0 and U>0
    sizes=[block(row,u,v) for u in range(33) for v in range(min(32-u,b)+1) if (u+v)%2==0]
    return len(sizes),sum(sizes)


def prices():
    data=json.loads(Path(__file__).with_name('price49.json').read_text())
    assert len(data)==19
    stats=[price(row) for row in data]
    print('prices, primitive blocks, pivots',len(data),*map(sum,zip(*stats)))
    return data


def bound(h,g,data):
    m=49
    d=16-Q(240*m+h,m*m)
    assert d>10 and 0<g<=850
    lines=[[(Q(0),Q(0))]]
    for n in range(1,m):
        p=min(Q(16,n),Q(16,m)+up(Q(g*(m-n)*n,2000*m))/n)
        a=1/(4*(d-1)) if p>Q(12,25) else direction(m,d,p)
        lines.append([(n*up(a),Q(0))])
    for b,i,A,B,U in data:
        y=Q(i,20)
        lines[m-b].append((up(Q(U,10**6)/d)/(1-y),-y/(1-y)))
    lines.append([(Q(0),Q(1))])
    T=up((544-m*(1-Q(17,m)**2))/d)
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
