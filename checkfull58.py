"""Checks of paired eigenvalues, moves and error detection."""
from fractions import Fraction as R
from math import comb as C,prod
import verifyfull58 as V
import replayfull58 as A
from checkrange66 import reject

def trial(r0):
    from itertools import permutations
    q=(r0,17-r0,12);m=29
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
    top=sum(R(z*(30-z),87) for z in q)
    # Remove the nonpaired cap. At r=8 use the final case, with positive error costs.
    rows,sizes=V.raw(r0,caps,top,R(6,5),4 if r0==8 else 0)
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[-1]==0
    f=[R(420784,1305),R(210392,435),R(6281704,10005),R(1427660,2001)][r0-5]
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
    return len(rows),len(pairs)

def moves(caps,r):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    m=29;j=(r,17-r,12)
    b=[2*q for q in j]
    _,_,H,e,_,_=V.settings(r)
    rows,sizes=V.raw(r,caps,H,e)
    def val(key):
        if not key:return 1
        if len(key)==4:
            def col(a,t,u):
                return int(t==u==a-1) if a<4 else R((t==a-4)+(u==a-4),2)
            return sum((C(b[t],2) if t==u else b[t]*b[u])*prod(col(j,t,u) for j in key[1:])
                       for u in range(3) for t in range(u+1))
        i,k,h=key
        return C(b[i],h) if i==k else 0
    def evalrow(pos):return sum(v*val(key) for key,v in rows[pos].items())
    def ratio(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
        c=R(C(j[u],d)*C(m-j[u]+d,d),C(j[a]+d,d)*C(m-j[a],d))
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,r),C(m,x)*C(17,r)*C(m-j[1],r))
        assert x+y<=16 or (x+y==17 and x<=r)
        return c
    def allow(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u))for i,q in enumerate(j))
        ok=(x+y<17) or (x+y==17 and x<=r)
        assert ok==V.permitted(j,u,a,d)
        return ok
    p=R(sum(C(w,2)for w in j),3*C(m,2))
    mass=sum(C(x,2) for x in b)
    assert evalrow(-1)==(H-p)**2*(H-e)+mass*(R(1,3)-p)**2*(e-R(1,3))+(C(58,2)-mass)*p*p*e
    if r==5:assert evalrow(7)==-1
    pos=7+(r==5)+2*(b[0]*2+b[1]+3)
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
    assert (count,pos-start)==[(4,24),(4,24),(3,27),(4,27)][r-5]
    return count+pos-start




def main():
    from copy import deepcopy
    assert V.source()==A.source()
    wrong=0
    for r,(v,tree,lp,w,cases) in enumerate(V.source(),5):
        print('half-cut, rows and spectra, move quantities',r,trial(r),moves([R(*t)for t in w],r),flush=True)
        for fn in (V.verify,A.verify):
            for case,(den,idx,values) in enumerate(cases):
                for i in (0,5,6,7,133,527,-23,-2,-1):
                    y=values.copy();y[i]+=1
                    wrong+=reject(fn,r,w,den,idx,y,case)
                wrong+=reject(fn,r,w,0,idx,values,case)
                wrong+=reject(fn,r,w,den,idx[1:],values,case)
                if r==8:wrong+=reject(fn,r,w,den,idx,values,(case+1)%4)
        for fn in (V.bound,A.bound):
            for i in (0,):
                bad=deepcopy(lp);bad[i][0]=0
                wrong+=reject(fn,r,v,tree,bad,w)
            bad=deepcopy(tree)
            next(a for a in bad if type(a)==list)[0]=0
            wrong+=reject(fn,r,v,bad,lp,w)
            bad=deepcopy(w);bad[2]=[2,1]
            wrong+=reject(fn,r,v,tree,lp,bad)
    for fn in (V.bound,A.bound):
        for i,value in ((3,[601,100]),(4,[641,100])):
            bad=deepcopy(w);bad[i]=value
            wrong+=reject(fn,8,v,tree,lp,bad)
        bad=v.copy();bad[1]+=1000000
        wrong+=reject(fn,8,bad,tree,lp,w)
    for fn in (V.branches,A.sector):
        for d in range(1,5):
            seq=lp[d]
            wrong+=reject(fn,d,seq[:1] if len(seq)>1 else [])
            for j in (0,next(x for x,v in enumerate(seq)if type(v[0])==list)):
                bad=deepcopy(seq)
                if type(bad[j][0])==int:bad[j][1]=0
                else:bad[j][0][0]=0
                wrong+=reject(fn,d,bad)
            for k in (-1,3):
                bad=deepcopy(seq)
                prices=next(x for x,_ in bad if type(x)==list)
                prices[k]=-1 if k==-1 else prices[k]+10**13
                wrong+=reject(fn,d,bad)
            if d in (2,3):
                for lo,hi in [(-40,-4),(-4,None)]:
                    bad=deepcopy(seq)
                    for a,t in bad:
                        if type(a)==list:a[lo:hi]=[0]*len(a[lo:hi])
                    wrong+=reject(fn,d,bad)
    print('rejected',wrong)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
