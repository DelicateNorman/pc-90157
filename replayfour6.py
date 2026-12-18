"""Independent reconstruction in transfer weights. Standard library only."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement,permutations
from collections import defaultdict
from math import comb as C, factorial as fac, prod
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError('enable assertions')

D=(4,6,10)
sizes=(2,2,1,2,1,2,3,2,3,2,3,4)


def blocks(y):
    z=iter(y[17:])
    out=[]
    for n in sizes:
        G=[[0]*n for _ in range(n)]
        for i,j in combinations_with_replacement(range(n),2):
            G[i][j]=G[j][i]=next(z)
        out.append(G)
    assert next(z,None) is None
    return out


def pivots(y,t):
    assert len(y)==65 and all(type(v)==int for v in y) and min(y[5:17])>0
    for i,M in enumerate(blocks(y)):
        if i==1 and t==22:
            assert M[1]==[0,0] and M[0][0]>0
            continue
        # Fraction-free Schur complements.
        d=1
        while M:
            a=M[0][0]
            assert a>0
            R=[[a*x-r[0]*b for x,b in zip(r[1:],M[0][1:])] for r in M[1:]]
            assert all(x%d==0 for r in R for x in r)
            M=[[x//d for x in r] for r in R]
            d=a


@cache
def trace(a,b,l):
    # Invert the alternating binomial split from the transfer norms.
    v=[]
    for i in range(a+1):
        s=C(b-l,i)*C(a+i-l,i)
        v.append((-1)**i*(s-sum((-1)**j*C(b-j,i-j)*v[j] for j in range(i))))
    return v


def test(m,table):
    N=2*m
    y=[sum(v*(m-7)**j for j,v in enumerate(col)) for col in zip(*table,strict=True)]
    mats=blocks(y)
    r=[Q(k*(m+1-k),m) for k in (2,3,5)]
    l=[(C(2*k,2)-u)/(C(N,2)-1) for k,u in zip((2,3,5),r)]
    d=[a-b for a,b in zip(r,l)]
    p,q=d[1]/d[0],d[2]/d[0]
    Z=[[-l[i]]+[int(j==i) for j in range(3)] for i in range(3)]
    H=[[x-s*z for x,z in zip(g,Z[0])] for s,g in zip((p,q),Z[1:])]
    J=[v[1:] for v in H]
    R=[]
    for i in range(2):
        a=l[i]/l[2]
        b=(r[i]/r[2]-a)/d[2]
        R.append([b*l[2]-a,0,0,-b])
    R+=H
    cubic=defaultdict(int)
    def add(G,v,w):
        for i,row in enumerate(G):
            for j,x in enumerate(row):
                for a,b1 in enumerate(v[i]):
                    if not b1:continue
                    for b,b2 in enumerate(v[j]):
                        if not b2:continue
                        for s,c in w.items():
                            cubic[tuple(sorted((a,b,s)))]+=x*b1*b2*c
    for i in range(3):
        add(mats[5+2*i],H,{i+1:1})
        add(mats[6+2*i],Z,{0:r[i],i+1:-1})
    add(mats[-1],R,{3:1})
    for i in range(2):
        for j,v in enumerate(R):
            for a,x in enumerate(v):
                cubic[tuple(sorted((0,i+1,a)))]+=2*mats[-1][i][j]*x
    assert not any(s for (i,j,k),s in cubic.items() if i>0)
    f=Q((fac(m)//(fac(2)*fac(3)*fac(m-5)))**2,C(m,2)*C(m,3)*C(m,5))
    # For distinct degrees use normalized weights, not T coordinates.
    # Set each block mass to 1 by eliminating its first column.
    from itertools import combinations
    pairs=list(combinations(D,2))
    def col(pair,level):
        a,b=pair
        h=trace(a,b,level)
        return [s-z for s,z in zip(h,trace(a,b,0))]
    labels=[None]+[(a,a,j) for a,n in zip(D,(2,3,2)) for j in range(1,n+1)]
    for a,b in pairs:labels.extend((a,b,j) for j in range(1,a+1))
    for key in labels:
        c=int(key is None)
        def T(a,b,i):
            if a==b:
                j=min(i,a-i)
                return c if not j else int(key==(a,a,j))
            a,b=sorted((a,b))
            if key is None:return trace(a,b,0)[i]
            return col((a,b),key[2])[i] if key[:2]==(a,b) else 0
        def primitive(a,b,s):
            return sum(Q((-1)**j*C(a-s+j,j)*C(b-s+j,j),C(N-2*s+j+1,j))*T(a,b,s-j)
                       for j in range(s+1))
        def gram(s,ds,V):
            return [[sum(x*y*primitive(a,b,s) for x,a in zip(row,ds) for y,b in zip(v,ds))
                     for v in V] for row in V]
        def dot(A,B):return sum(x*y for g,h0 in zip(A,B) for x,y in zip(g,h0))
        def basic(i):
            if i==0:return c
            return int(key==(4,6,i))
        def transfer(a,b,r,j):return C(b-j,b-r)*C(a+b-r-j,b-r)
        def S(a,b,r):
            return sum(basic(j)*(transfer(a,b,r,j)-(transfer(a,b,r,0) if j else 0))
                       for j in range(5))
        F=S(4,6,0)
        total=sum(y[j]*(T(a,4,1)+T(a,6,1)-T(a,10,1)) for j,a in enumerate(D))
        total+=y[3]*(T(4,10,4)-F)+y[4]*(T(6,10,6)-F)+y[5]*(F-c*f)
        it=iter(y[6:17])
        for a,b in pairs:
            for i in range(1,a,2):
                total+=next(it)*int(key==(a,b,i))
                if a==4:
                    q0=sum(Q((-1)**j*C(i+j,j)**2,C(N-a-b+2*i+j+1,j))*T(a,b,i+j)
                           for j in range(a-i+1))
                    total+=next(it)*q0
        assert next(it,None) is None
        for s,A in zip((1,3,5),mats):
            ds=D[1:2] if s==5 else D[:2]
            total+=dot(A,[[primitive(a,b,s) for b in ds] for a in ds])
        total+=dot(mats[3],gram(2,D,J))
        total+=dot(mats[4],gram(4,D[:2],[[-3+Q(6,m-2),1]]))
        for (i,j,k),v in cubic.items():
            if i:continue
            if j:total+=v*T(D[j-1],D[k-1],2)
            else:total+=v*c*(C(D[k-1],2) if k else C(N,2))
        def cross(j):return (-1)**j*C(8-j,2-j)*15 if j<=2 else 0
        off=sum(basic(j)*(cross(j)-(cross(0) if j else 0)) for j in range(5))
        top=[[S(6,4,2),off],[off,S(4,6,2)]]
        z=mats[-1]
        total+=dot(z,top)/f
        total+=(c-F/f)*Q(36*z[0][0]+180*z[0][1]+225*z[1][1],45)
        assert total==0,(m,key,total)


def controls(data):
    def reject(fn,*a):
        try:fn(*a)
        except AssertionError:return
        raise AssertionError('corrupt list accepted')
    n=0
    for t,w in enumerate(data):
        pivots(w,t)
        for i in range(5,17):
            b=w.copy();b[i]=-1
            reject(pivots,b,t);n+=1
        a=17
        for size in sizes:
            for j in range(size):
                z=w.copy();z[a]=-1
                reject(pivots,z,t);n+=1
                a+=size-j
        assert a==65
    z=data[-1].copy();z[21]=1
    reject(pivots,z,22)
    print('damaged scalar signs, diagonal entries and off-diagonal:',n+1)
    for j in (0,5,6,7,20,24,27,29,36,55,62):
        z=[w.copy() for w in data]
        z[0][j]+=1
        reject(test,13,z)
    print('damaged identities: 11')


if __name__=='__main__':
    table=json.loads(Path(__file__).with_name('four6.json').read_text())
    assert len(table)==23
    controls(table)
    for m0 in range(7,130):
        test(m0,table)
    print('alternate reconstruction at all m from 7 to 129')
