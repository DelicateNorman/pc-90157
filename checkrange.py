"""Supplementary independent checks for the three intervals at m=177,...,315."""
from decimal import localcontext
from fractions import Fraction as R
import gzip
from itertools import combinations
import json
from math import comb as C, prod
from pathlib import Path

import checktwelve28 as T
import checkdiag28 as D
import verifyrange26 as V
import replayrange26 as A
import verifyrange28 as B
import replayrange28 as E


def high_orders():
    # Sparse complex inputs of degrees 12 and 14 with a variable shared orbital.
    def sign(A,B):return (-1)**sum(i>j for i in A for j in B)
    def add(z,k,t):z[k]=z.get(k,0)+t
    def ip(a,b):return sum(x.conjugate()*b.get(k,0) for k,x in a.items())
    for h in (4,6):
        core=frozenset(range(h-1))
        X={core|{i}|set(range(12,24-h)):v for i,v in enumerate([1,2j,1-1j],9)}
        Y={core|{i}|set(range(25,39-h)):v for i,v in enumerate([1+2j,1,-1j],9)}
        assert all(len(s)==12 for s in X) and all(len(s)==14 for s in Y)
        T=[{} for _ in range(13)]
        A,B={},{}
        for s,x in X.items():
            for t,y in Y.items():
                overlap=s&t
                for k in range(len(overlap)+1):
                    for p in combinations(overlap,k):
                        I=frozenset(p)
                        add(T[k],(s-I,t-I),x*y.conjugate()*sign(I,s-I)*sign(I,t-I))
                for a,b,D in ((s,t,A),(t,s,B)):
                    for p in combinations(a-overlap,h-len(overlap)):
                        I=overlap.union(p)
                        add(D,(I,(a-I)|b),x*y*sign(I,a-I)*sign(a-I,b))
        tr=[(-1)**k*ip(t,t) for k,t in enumerate(T)]
        assert ip(A,A)==sum(C(12-k,h)*v for k,v in enumerate(tr))
        assert ip(B,B)==sum(C(14-k,h)*v for k,v in enumerate(tr))
        assert ip(A,B)==sum(C(k,h)*v for k,v in enumerate(tr))!=0
        assert ip(A,A).real*ip(B,B).real>abs(ip(A,B).real)**2


def trial(m,q,h,edge,mode):
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        for a in (i,j):
            assert sum(dim(k-2*t)*eig(q[a],k,t) for t in range(k//2+1))==C(2*q[a],k)
        return sum(dim(k-2*t)*eig(q[i],k,t)*eig(q[j],k,t) for t in range(k//2+1))
    def cub(i,t):
        return eig(q[i-1],2,t) if i<4 else R(q[i-4],m)
    def coord(key):
        if not key:return R(1)
        if len(key)==3:return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    rows,sizes=V.system(m,R(edge,10),caps,h,mode)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[:off+2]==[0]*(off+1)+[1]
    for n in sizes:
        M=[[R(0)]*n for _ in range(n)]
        for i in range(n):
            for j in range(i+1):
                M[i][j]=M[j][i]=res[off]/(1+(i!=j))
                off+=1
        for i in range(n):
            p=M[i][i]
            assert p>=0
            if not p:assert not any(M[i][i:])
            else:
                for j in range(i+1,n):
                    for k in range(i+1,n):
                        M[j][k]-=M[j][i]*M[i][k]/p
    assert off==len(rows)
    return len(rows)

def moves(m,r,k):
    j=[r,k,m-r-k]
    f=R(C(r+k,r)*C(m-k,r),C(m,r))
    counts=[0,0]
    for u in range(1 if r==7 else 2):
        for a in range(3):
            if u==a:continue
            for s in (1,2,3):
                x,y,z=sorted(t+s*((i==a)-(i==u)) for i,t in enumerate(j))
                if [x,y]==[r,k]:
                    assert u==1 and a==0 and s==k-r
                elif x<=3 or x+y<=12 or (x,y) in [(4,9),(5,8),(4,10),(5,9)]:
                    pass
                elif (x,y)==(6,7):
                    assert r+k==14
                elif (x,y)==(6,8):
                    assert r==k==7
                else:
                    assert (x,y)==(7,7) and (r,k,u,a,s)==(6,8,1,0,1)
                    continue
                ratio=R(C(x+y,x)*C(x+z,x),C(m,x))/f
                assert ratio==R(C(j[u],s)*C(m-j[u]+s,s),C(j[a]+s,s)*C(m-j[a],s))
                if s==1:counts[0]+=1
                else:counts[1]+=2 if r==7 else 3
    assert counts=={(6,7):[4,24],(6,8):[3,24],(7,7):[2,8]}[r,k]
    return counts

def stress(r,k,rec):
    short=r+k==13
    if short:
        raw=V.check
        alt=A.replay
        m,e,mode=rec[1:4]
        tests=[rec[:3]+[1-mode]+rec[4:]]
    else:
        raw=lambda z:B.check(r,z)
        alt=lambda z:E.replay(r,z)
        tests=[]
    tests.extend([rec[:-1]+[rec[-1][:-1]],rec[:-2]+[rec[-2][::-1],rec[-1]],
                  rec[:-3]+[rec[-3]+1]+rec[-2:]])
    i=2 if r==6 else 1
    for delta in (-2,1):tests.append(rec[:i]+[rec[i]+delta]+rec[i+1:])
    for pos in (0,3,4,5,6,7,27,46,57,82,88,89,105,111,112,121,126,140,145,146,152,-1):
        z=rec[-1][:]
        z[pos]+=1
        tests.append(rec[:-1]+[z])
    n=0
    for test in tests:
        n+=T.reject(raw,test)
        n+=T.reject(alt,test)
    return n


def check(r,k,name):
    samples=(177,199,230,231,249,250,315)
    short=r+k==13
    V0,A0=(V,A) if short else ((B.T,E.T) if r==6 else (B.D,E.D))
    tests=bad=trial_rows=pair=extra=0
    least=1
    points=[]
    gap_fn=T.gaps if r==6 else D.gaps
    with gzip.open(Path(__file__).with_name(name+'.jsonl.gz'),'rt') as f:
        for line in f:
            z=json.loads(line)
            m,e=z[7-r:9-r]
            v,w=z[-5:-3]
            points.append(m)
            a,b=moves(m,r,k)
            pair+=a
            extra+=b
            if m in samples:
                bad+=stress(r,k,z)
                if short:trial_rows+=trial(m,[r,k,m-r-k],6,e,z[3])
                else:trial_rows+=D.trial(m,[r,k,m-r-k],6,e,r==7)
            for i in range(10):
                u=v[:]
                y=w[:]
                if i<4:u[i]=1
                else:y[i-4]=[100001,100000]
                bad+=T.reject(V0.parameters,k,m-r-k,u,y)
                bad+=T.reject(A0.validate,m,u,y)
            with localcontext() as ctx:
                ctx.prec=80
                for t in gap_fn(k,m-r-k,v,w):
                    assert t>0
                    tests+=1
                    least=min(least,t)
    for fn in ((V.coverage,A.cover) if short else (B.coverage,E.cover)):
        fn(points)
        for i in (0,53,54,72,138):
            bad+=T.reject(fn,points[:i]+points[i+1:])
            bad+=reject_duplicate(fn,points,i)
    print(name,'moves',pair,'higher traces',extra,'paired entries',trial_rows)
    print('decimal checks',tests,'least',least,'rejections',bad)


def reject_duplicate(fn,points,i):
    test=points[:]
    test[i]=test[i-1]
    return T.reject(fn,test)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    high_orders()
    print('Complex crossed removal tests, degrees 12 and 14, orders 4 and 6')
    import sys
    if len(sys.argv)==1 or sys.argv[1]=='6':
        check(6,7,'range26')
        check(6,8,'range28-6')
    if len(sys.argv)==1 or sys.argv[1]=='7':
        check(7,7,'range28-7')
