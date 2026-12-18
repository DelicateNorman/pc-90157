"""Paired and determinant examples, primitive normalization and negative controls."""
from decimal import localcontext
from fractions import Fraction as Q
from itertools import permutations
from math import comb
from copy import deepcopy
from checkedges30 import gaps, reject, moves
from checkedges30 import prod, C, R
import verifyinner30 as V
import replayinner30 as A


def trial(r,m,edge):
    q=(r,15-r,m-15)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        if i==j==2 and m>30:
            return sum(dim(k-2*t)*eig(15,k,t)**2 for t in range(k//2+1))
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
    hu=sum(caps[3:])*R(10000,3) if r>=6 else 0
    rows,sizes=V.system(r,m,R(edge,10),caps,hu)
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

def tangent_sign(K):
    m=sum(K)
    from integer import wedge,adjoint,norm,mult
    from math import factorial as fac
    # Two whole pairs. Vary their opposite phases, then rotate two
    # orbitals across the pairs by a real or imaginary off-diagonal generator.
    w={3:(1,0),12:(1,0)}
    for z in ({3:(0,1),12:(0,-1)},{6:(-1,0),9:(-1,0)},{6:(0,-1),9:(0,1)}):
        assert norm(z)==2 and not adjoint(w,z)
        assert wedge(z,z)=={15:(2,0)}
        y={i:mult(c,(0,1)) for i,c in z.items()}
        assert wedge(y,y)=={15:(-2,0)}
    # Count lifts on the remaining pairs independently.
    for i,j,k in permutations(K):
        assert Q(comb(m-2,i-1),comb(m,i))==Q(i*(m-i),m*(m-1))
        def count(a,b,c):return fac(a+b+c)//(fac(a)*fac(b)*fac(c))
        for h in range(1,min(i,j)+1):
            u=Q(count(i-h,j-h,k),count(i,j,k))
            t=u*u*Q(comb(m,i)*comb(m,j),comb(m-2*h,i-h)*comb(m-2*h,j-h))
            assert t==Q(comb(i,h)*comb(j,h),comb(m-i,h)*comb(m-j,h))



def bad(rec):
    r,m,e,v,w,hu,p,lp,ys,d,idx,y,tree=rec
    count=0
    if not hu:
        for method in (V.check,A.replay):
            count+=reject(method,rec[:9]+[d+1,idx,y,tree])
            for i in (5,7,-1):
                q=y.copy()
                q[i]+=1
                count+=reject(method,rec[:11]+[q,tree])
        return count
    ks=(r,15-r,m-15)
    eta=[-(-a//10**6) for a in v[1:]]
    P=Q(p,100)
    H=Q(hu,10000)
    tau=1-Q(2,m-r+1)
    for method in (V.check,A.replay):
        count+=reject(method,rec[:-1]+[[None]])
        count+=reject(method,rec[:-1]+[[4]])
        for i,x in ((0,0),(4,10**25),(10,10**24),(-1,-1)):
            t=deepcopy(tree)
            row=next(w for w in t if isinstance(w,list))
            row[i]=x
            count+=reject(method,rec[:-1]+[t])
        count+=reject(method,rec[:6]+[1]+rec[7:])
    for i in (0,4):
        t=deepcopy(ys)
        t[0][0][i]=0
        count+=reject(A.tail,ks,H,t)
        count+=reject(V.line,m,r,V.direction(tau,H)+V.direction(tau,Q(49,20)),t[0][0])
    t=deepcopy(lp)
    t[2][0]=-10**12
    for u,a in ((H,t),(H-Q(1,100),lp)):
        count+=reject(V.head,ks,[Q(z,1000) for z in eta],P,u,tau,a)
        count+=reject(A.active,ks,v,u,P,a)
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with localcontext() as ctx:
        ctx.prec=95
        data=V.records()
        trials=moves_checked=tests=0
        count=reject(V.cover,data[:-1])+reject(V.cover,data[1:]+data[-1:])
        for rec in data:
            r,m,e,v,w,h,*_=rec
            checks=list(gaps(r,15-r,m-15,v,w))
            assert min(checks)>0
            tests+=len(checks)
            caps=[R(x,y) for x,y in w]
            trials+=trial(r,m,e)
            moves_checked+=moves(r,m,e,caps,h)
            if h:tangent_sign((r,15-r,m-15))
            count+=bad(rec)
        print('paired entries, determinant checks, cap differences, corruptions',trials,moves_checked,tests,count)
        print('real and imaginary tangents and all common primitive factors checked')
