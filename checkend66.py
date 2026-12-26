"""Independent spectra, move factors, arithmetic and error-detection tests."""
from fractions import Fraction as R
from itertools import permutations
from math import comb as C,prod,factorial
from unittest.mock import patch
from checkrange66 import reject
import verifyend66 as V,replayend66 as A
from dataend66 import triples,branches
from verifyfour66 import fourth
from replayfour66 import check_floor
def trial(r0):
    from itertools import permutations
    q=triples[r0];m=33
    def eig(r,k,t):
        u=k-2*t
        if r<u+t:return R(0)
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
    top=sum(R(z*(34-z),99) for z in q)
    rows,sizes=V.raw(r0,caps,top,R(6,5),4+len(branches[r0]))
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[-1]==0
    f=R(C(q[0]+q[1],q[0])*C(q[2]+q[0],q[0]),C(33,q[0]))
    pairs=sorted(set((i+j,2*i)for i,j,h in permutations(q)))
    for r,k in pairs:
        spectrum=[eig(r,k,t) for t in range(k//2+1)]
        assert spectrum[-1]==f>max(spectrum[:-1])
        for i,val in enumerate(reversed(spectrum)):
            x=k//2-i;y=r-k//2-i
            other=R(C(m-2*i,x)*C(m-2*i-x,y)**2,C(m-2*i,y)*C(m,r)) if y>=0 else 0
            assert other==val
        assert sum(dim(k-2*t)*v for t,v in enumerate(spectrum))==C(2*r,k)
    assert res[:off+2]==[0]*(off+1)+[1]
    for idx,n in enumerate(sizes):
        if V.params[r0] and idx==len(sizes)-3:
            # The case row is conditional on a nonpaired maximum.
            assert n==1
            off+=1
            continue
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
    return len(rows),len(pairs)


def value(t):
    return R(prod(factorial(33-z) for z in t),factorial(33)*prod(factorial(z) for z in t))

def count():
    allj=set()
    new={13:[],17:[]}
    for n in range(2,33):
        for k in range(1,n):
            q=tuple(sorted((k,n-k,33-n)))
            assert value(q)==R(C(n,k)*C(33-n+k,k),C(33,k))
            allj.add(q)
            for r in new:
                if triples[r]==q:new[r].append((2*k,2*(n-k)))
    assert len(allj)==91 and list(map(len,new.values()))==[6,3]
    assert value(triples[13])==R(26395237,13485)
    assert value(triples[17])==R(184766659,80910)
    for r,cuts in new.items():
        j=triples[r]
        print('row, ordered cuts and paired checks',r,cuts,trial(r))
        for a,d in permutations(range(3),2):
            t=list(j)
            f=value(j)
            for q in range(1,4):
                f*=R(t[a]*(34-t[a]),(1+t[d])*(33-t[d]))
                t[a]-=1;t[d]+=1
                assert f==value(t)
                factor=R(103,100) if r==13 and tuple(sorted(t))==triples[17] else 1
                assert V.scale(j,a,d,q)==factor
                if q<=2 and V.prefix_move(j,a,d,q):assert factor==1
                if sorted(t)!=list(j):assert A.endpoint_factor(t)==factor

def controls():
    assert V.source()==A.source()
    count()
    for k,(_,_,_,w,data) in zip((13,17),V.source(),strict=True):
        bad=0
        for c,(den,idx,y) in enumerate(data):
            caps=[R(*p) for p in w]
            _,_,H,x,_,_=V.settings(k)
            if c>=5:
                top,edge=branches[k][c-5]
                x=R(edge,100)
                if top:H=R(top,100)
            rows=V.raw(k,caps,H,x,c)
            blocks=list(A.alternate(k,caps,c))
            with patch.object(V,'raw',return_value=rows),patch.object(A,'alternate',return_value=blocks):
                for fn in (V.verify,A.verify):
                    fn(k,w,den,idx,y,c)
                    for i in (0,5,6,7,125,134,158,172,250,-24,-23,-2,-1):
                        alt=y.copy()
                        alt[i]+=1
                        bad+=reject(fn,k,w,den,idx,alt,c)
                    bad+=reject(fn,k,w,0,idx,y,c)
                    bad+=reject(fn,k,w,den,idx[:-1],y,c)
            for fn in (V.verify,A.verify):bad+=reject(fn,k,w,den,idx,y,(c+1)%len(data))
        for f in (fourth,check_floor):
            for j in range(len(branches[k])-1):bad+=reject(f,k,j,30)
        print('rejections',k,bad,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    controls()
