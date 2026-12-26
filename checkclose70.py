"""Checks of paired eigenvalues, moves and error detection."""
from fractions import Fraction as R
from math import comb as C,prod
import verifyclose70 as V
import replayclose70 as A
from checkrange66 import reject
from verifyclose70 import triples,prefix70

def trial(r0):
    from itertools import permutations
    q=triples[r0];m=35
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
        if len(key)==3:
            if key[:2]==(2,2) and 2*q[2]>m:
                k=key[2]
                return sum(dim(k-2*t)*eig(m-q[2],k,t)**2 for t in range(k//2+1))
            return mixed(*key)
        return sum(dim(2-2*t)*prod(cub(i,t) for i in key[1:]) for t in (0,1))
    caps=[R((r+1)*(m-r),m) for r in (*q,*(m-u for u in q))]
    top=sum(R(z*(36-z),105) for z in q)
    # Return to the paired endpoint and keep exactly the moves of this row.
    from unittest.mock import patch
    good={(a,c,d):V.prefix_move(q,a,c,d)for a in range(3)for c in range(3)if a!=c for d in range(1,4)}
    with patch.object(V,'prefix_move',lambda j,a,c,d:good[a,c,d]):
        rows,sizes=V.raw(r0,caps,top,R(6,5),5*bool(V.params[r0]))
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[-1]==0
    f=R(C(q[0]+q[1],q[0])*C(q[2]+q[0],q[0]),C(35,q[0]))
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

def moves(caps,r):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    m=35;j=triples[r]
    b=[2*q for q in j]
    _,_,H,e,_,_=V.settings(r)
    # Disjoint test determinants require the coefficients before
    # imposing equality of two input forms.
    rows,sizes=V.raw(r,caps,H,e,0,False)
    def val(key):
        if not key:return 1
        if len(key)==4:
            def col(a,t,u):
                return int(t==u==a-1) if a<4 else R((t==a-4)+(u==a-4),2)
            return sum((C(b[t],2) if t==u else b[t]*b[u])*prod(col(j,t,u) for j in key[1:])
                       for u in range(3) for t in range(u+1))
        i,k,h=key
        return C(min(b[i],2*m-b[i]),h) if i==k else 0
    def evalrow(pos):return sum(v*val(key) for key,v in rows[pos].items())
    def ratio(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
        c=R(C(j[u],d)*C(m-j[u]+d,d),C(j[a]+d,d)*C(m-j[a],d))
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,j[0]),C(m,x)*C(sum(j[:2]),j[0])*C(m-j[1],j[0]))
        assert (x+y,x)<=(sum(j[:2]),j[0])
        return c
    def allow(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u))for i,q in enumerate(j))
        ok=(x+y,x)<=(sum(j[:2]),j[0])
        assert V.prefix_move(j,u,a,d)==ok
        return ok
    p=R(sum(C(w,2)for w in j),3*C(m,2))
    mass=sum(C(x,2) for x in b)
    assert evalrow(-1)==(H-p)**2*(H-e)+mass*(R(1,3)-p)**2*(e-R(1,3))+(C(70,2)-mass)*p*p*e
    pos=7+(len(set(j))<3)+2*(b[0]*2+b[1]+3)
    start=pos
    for u,a in ((0,1),(0,2),(1,0),(1,2),(2,0),(2,1)):
        for d in (2,3):
            if not allow(u,a,d):continue
            for i in range(3):
                right=ratio(u,a,d)*(i!=a)-(i==u)
                assert evalrow(pos)==C(b[i],2*d)*right
                pos+=1
    count=0
    for a,idx in enumerate(i for i,t in enumerate(sizes) if t==8):
        idx+=6
        for u in range(3):
            if u==a or not allow(u,a,1):continue
            assert sizes[idx]==6
            q=5+sum(v*(v+1)//2 for v in sizes[:idx])
            assert evalrow(q)==ratio(u,a,1)*C(2*m-b[a],2)-C(b[u],2)
            idx+=1
            count+=1
    assert count==sum(allow(u,a,1)for u in range(3)for a in range(3)if u!=a)
    assert pos-start==3*sum(allow(u,a,d)for d in (2,3)for u in range(3)for a in range(3)if u!=a)
    return count+pos-start




# Reuse only the fixed coefficient arrays when changing prices.
# The two verification programs themselves always build fresh arrays.
def main():
    from functools import lru_cache
    from unittest.mock import patch
    raw,alternate=V.raw,A.alternate
    @lru_cache(2)
    def rows(r,caps,*args):return raw(r,caps,*args)
    @lru_cache(2)
    def blocks(r,caps,*args):return list(alternate(r,caps,*args))
    with patch.object(V,'raw',lambda r,c,*args:rows(r,tuple(c),*args)), \
         patch.object(A,'alternate',lambda r,c,*args:iter(blocks(r,tuple(c),*args))):
        controls()

def controls():
    from copy import deepcopy
    assert V.source()==A.source()
    from itertools import permutations
    from math import factorial
    def val(t):
        return R(prod(factorial(35-u)for u in t),factorial(35)*prod(factorial(u)for u in t))
    known=set()
    def earlier(t):
        return sum(t[:2])<=15 or t[0]<=4 or t in known
    cuts=set()
    allcases=set()
    for n in range(2,35):
        for k in range(1,n):
            j=tuple(sorted((k,n-k,35-n)))
            assert val(j)==R(C(n,k)*C(35-n+k,k),C(35,k))
            allcases.add(j)
            if not earlier(j):cuts.add(j)
    assert len(allcases)==102 and len(cuts)==32
    assert triples==sorted(cuts,key=lambda j:(j[0]+j[1],j[0]))[:len(triples)]
    for j in triples:
        assert not earlier(j)
        for k in j:
            if 2*k < 16 or k==8 and sum(j[:2])>16:assert earlier(tuple(sorted((k,k,35-2*k))))
        for v in j:
            for a in (1,2,3):assert earlier(tuple(sorted((v,a,35-v-a))))
        for a,c in permutations(range(3),2):
            t=list(j)
            f=val(t)
            for d in (1,2,3):
                f*=R(t[a]*(36-t[a]),(1+t[c])*(35-t[c]))
                t[a]-=1;t[c]+=1
                u=tuple(sorted(t))
                assert f==val(u)
                assert V.prefix_move(j,a,c,d)==(earlier(u) or u==j)
        known.add(j)
        print('value',j,val(j))
    wrong=0
    for r,(v,tree,lp,w,cases) in enumerate(V.source()):
        if r not in selected:continue
        print('index, rows and spectra, move quantities',r,trial(r),moves([R(*t)for t in w],r),flush=True)
        for fn in (V.verify,A.verify):
            for case,(den,idx,values) in enumerate(cases):
                # On the repeated-pair subspace the equality at index 7
                # is identically zero. Perturb its price outside the
                # permitted sign range. Use nonzero rows for unit changes.
                for i in (0,5,6,7,8,10,12,14,16,18):
                    y=values.copy()
                    if i==7 or (r==30 and i in (10,14,18)):y[i]=-abs(y[i])-1
                    else:y[i]+=1
                    wrong+=reject(fn,r,w,den,idx,y,case)
                other=(case+1)%len(cases)
                if (r,case) in ((30,0),(31,1)):
                    # Identical purity tests on equal forms must pass.
                    fn(r,w,den,idx,values,other)
                    other+=1
                wrong+=reject(fn,r,w,den,idx,values,other)
                wrong+=reject(fn,r,w,0,idx,values,case)
                wrong+=reject(fn,r,w,den,idx[1:],values,case)
        for fn in (V.bound,A.bound):
            for i in (0,):
                bad=deepcopy(lp);bad[i][0]=0
                wrong+=reject(fn,r,v,tree,bad,w)
            bad=deepcopy(tree)
            next(a for a in bad if type(a)==list)[0]=0
            wrong+=reject(fn,r,v,bad,lp,w)
            bad=deepcopy(w);bad[2]=[2,1]
            wrong+=reject(fn,r,v,tree,lp,bad)
        for fn in (V.branches,A.sector):
            for d in prefix70[r]:
                seq=lp[d]
                wrong+=reject(fn,r,d,seq[:1] if len(seq)>1 else [])
                for j in sorted({0,next(x for x,v in enumerate(seq)if type(v[0])==list)}):
                    bad=deepcopy(seq)
                    if type(bad[j][0])==int:bad[j][1]=0
                    else:bad[j][0][0]=0
                    wrong+=reject(fn,r,d,bad)
                for k in (-1,3):
                    bad=deepcopy(seq)
                    prices=next(x for x,_ in bad if type(x)==list)
                    prices[k]=-1 if k==-1 else prices[k]+10**13
                    wrong+=reject(fn,r,d,bad)
    from verifycostlast70 import fourth
    from replaycostlast70 import check_floor
    for i in selected:
        for f in (fourth,check_floor):
            for j in range(len(V.floors[i])):
                if i==26 and j==0:
                    # Both bounds exceed 30.467 but fall short of 30.477.
                    assert f(i,j,30)>R(30467,1000)
                    wrong+=reject(f,i,j,40)
                else:
                    wrong+=reject(f,i,j,200 if i>=30 else 30)
    print('rejected',wrong)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    import sys
    selected=set(map(int,sys.argv[1:])) if sys.argv[1:] else set(range(30,len(triples)))
    assert selected<=set(range(len(triples)))
    main()
