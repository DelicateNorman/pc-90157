"""Checks of paired eigenvalues, moves and error detection."""
from fractions import Fraction as R
from math import comb as C,prod
import verifyall56 as V
import replayall56 as A
from checkrange66 import reject

def trial():
    q=(9,9,10);m=28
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
    rows,sizes=V.raw(caps,2,R(275,42),factor=R(1))
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[-1]==0
    f=R(1570426,2415)
    for r,k in [(18,18),(19,18),(19,20)]:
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
    return len(rows)

def moves(caps):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    r=9;m=28;j=(r,9,10)
    b=[2*q for q in j]
    rows,sizes=V.raw(caps,2)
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
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,r),C(m,x)*C(18,r)*C(m-j[1],r))
        assert x+y<=17 or (x,y,z) in (j,(8,10,10))
        return c
    p=R(117,1134)
    H=R(3112,525)
    e=R(11,10)
    mass=sum(C(x,2) for x in b)
    assert evalrow(-1)==(H-p)**2*(H-e)+mass*(R(1,3)-p)**2*(e-R(1,3))+(C(56,2)-mass)*p*p*e
    assert evalrow(7)==-1
    pos=8+2*(b[0]*2+b[1]+3)
    start=pos
    for u,a in ((0,1),(0,2),(1,0),(1,2),(2,0),(2,1)):
        for d in (2,3):
            for i in range(3):
                right=ratio(u,a,d)*(i!=a)-(i==u)
                assert evalrow(pos)==C(b[i],2*d)*right
                pos+=1
    count=0
    for a,idx in enumerate(i for i,t in enumerate(sizes) if t==8):
        idx+=6
        for u in range(3):
            if u==a:continue
            assert sizes[idx]==6
            q=5+sum(v*(v+1)//2 for v in sizes[:idx])
            assert evalrow(q)==ratio(u,a,1)*C(2*m-b[a],2)-C(b[u],2)
            idx+=1
            count+=1
    assert count==6 and pos-start==36
    return count+pos-start




def main():
    assert C(36,18)==9075135300
    assert C(38,18)==33578000610==C(38,20)
    trips=set()
    for y in range(2,28):
        for p in range(1,y):
            t=sorted([p,y-p,28-y])
            trips.add(tuple(t))
            assert t[2]>=11 or t in [[8,10,10],[9,9,10]]
            assert R(C(y,p)*C(28-y+p,p),C(28,p))==R(C(t[0]+t[1],t[0])*C(28-t[1],t[0]),C(28,t[0]))
    print('half-degrees',len(trips))
    print('paired rows',trial())
    row=V.source()
    assert row==A.source()
    tree,lp,w,records=row
    print('moves',moves([R(*v) for v in w]))
    wrong=0
    from copy import deepcopy
    for fn in (V.verify,A.verify):
        for branch,(den,I,Y) in enumerate(records):
            for i in (0,5,6,7,111,527,-23,-2,-1):
                y=Y.copy();y[i]+=1
                wrong+=reject(fn,[tree,lp,w,den,I,y],branch)
            wrong+=reject(fn,[tree,lp,w,0,I,Y],branch)
            wrong+=reject(fn,[tree,lp,w,den,I[1:],Y],branch)
            wrong+=reject(fn,[tree,lp,w,den,I,Y],(branch+1)%3)
    for fn in (V.branches,A.sector):
        for d in range(1,5):
            seq=lp[d]
            wrong+=reject(fn,d,seq[:-1])
            wrong+=reject(fn,d,seq+[seq[-1]])
            for j,entry in enumerate(seq):
                bad=deepcopy(seq)
                if type(entry[0]) is int:bad[j][1]=0
                else:bad[j][0][0]=0
                wrong+=reject(fn,d,bad)
            bad=deepcopy(seq)
            first=next(z for z in bad if type(z[0])==list)
            first[0][-1]=-1
            wrong+=reject(fn,d,bad)
            if d in (2,3):
                for start,end in ((-40,-4),(-4,None)):
                    bad=deepcopy(seq)
                    for prices,_ in bad:
                        if type(prices) is list:prices[start:end]=[0]*len(prices[start:end])
                    wrong+=reject(fn,d,bad)
    import replaydisk56 as rd
    wrong+=reject(rd.pair,500,60,90)
    wrong+=reject(rd.pair,528,60,80)
    # A sum of two squares on disjoint determinants checks the normalized
    # diagonal choice including degenerate A=B, A=-B and non-real phases.
    from checkprimitive80 import prodw,add,mass
    inputs=[{3:1},{3:-1},{12:1},{12:1j},{3:1,12:1j},{3:1j,12:1}]
    for a in inputs:
        for b in inputs:
            p,q=add(a,b),add(a,b,-1)
            assert mass(p)+mass(q)==2*(mass(a)+mass(b))
            assert add(prodw(p,p),prodw(q,q),-1)=={k:4*x for k,x in prodw(a,b).items()}
    print('polarization',len(inputs)**2)
    print('rejected',wrong)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
