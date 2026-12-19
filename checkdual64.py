"""Check the simultaneous comparison on paired and decomposable examples."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from math import prod, comb as C
import verifydual64 as V
import replaydual64 as A


def gaps(r,k,l,u,w):
    m=k+l+r
    sigma,*values=[D(v)/(10**9) for v in u]
    ks=(r,k,l)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    yield sigma-x
    for i,q in enumerate(ks):
        eta=values[i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        if i<2:yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
        for j,Q in ((i,q),(i+3,m-q)):
            n=m-Q
            d=D(w[j][0])/w[j][1]
            L=(((Q+1)*n-m*(1-eta**2))/d).sqrt()
            assert 1<d<D((Q+1)*n)/m
            # Maximize both parabolas, including endpoints (no branch flags).
            x=min((Q*(1-d/(Q+1))).sqrt(),L*Q/(2*(Q+1)))
            y=min((n*(n-d)/(n-1)).sqrt(),L/2)
            yield d-min(1+L*x-(1+1/D(Q))*x*x,L*y-y*y+(n-d)/(n-1))


def reject(fn,*args):
    try:fn(*args)
    except (AssertionError,ValueError):return 1
    raise AssertionError('accepted a corruption')


def trial(r,m,edge,co):
    q=(r,16-r,m-16)
    # Paired split spectrum, primitive degree u=h-2t with t full pairs.
    def eig(r,k,t):
        u=k-2*t
        if r<u+t or m-r<t:return R(0)
        return R(C(m-u,r-u-t)*C(m-r+t,t)**2,C(m-u,t)*C(m,r))
    def dim(u):return C(2*m,u)-(C(2*m,u-2) if u>1 else 0)
    def mixed(i,j,k):
        if i==j==2 and m>32:
            return sum(dim(k-2*t)*eig(16,k,t)**2 for t in range(k//2+1))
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
    rows,sizes=V.raw(r,m,R(edge,10),caps,R(0),R(0),co,R(0))
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[-2:]==[0,0]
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

def moves(r,m,e,caps,fee,lower,co,sq):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    j=(r,16-r,m-16)
    b=[2*q for q in j]
    rows,sizes=V.raw(r,m,R(e,10),caps,fee,lower,co,sq)
    def val(key):
        if not key:return 1
        if len(key)==4:
            def col(a,t,u):
                return int(t==u==a-1) if a<4 else R((t==a-4)+(u==a-4),2)
            return sum((C(b[t],2) if t==u else b[t]*b[u])*prod(col(j,t,u) for j in key[1:])
                       for u in range(3) for t in range(u+1))
        i,k,h=key
        if i==k==2 and m>32:return C(32,h)
        return C(b[i],h) if i==k else 0
    def evalrow(pos):return sum(v*val(key) for key,v in rows[pos].items())
    def ratio(u,a,d):
        x,y,z=sorted(q+d*((i==a)-(i==u)) for i,q in enumerate(j))
        c=R(C(j[u],d)*C(m-j[u]+d,d),C(j[a]+d,d)*C(m-j[a],d))
        assert c==R(C(x+y,x)*C(x+z,x)*C(m,r),C(m,x)*C(16,r)*C(m-j[1],r))
        if a<2 and j[u]-d>=4:
            assert x+y==16 and (4<=x<r or x==r==7)
            return c
        if a==2:assert x+y==16-d
        else:assert x<=3
        if j[u]-d==1:
            assert u==0 and d==3
            return caps[3-u-a]*R(C(m,r),C(16,r)*C(m-j[1],r))
        return c
    if lower:assert evalrow(-1)==32-R(512,m)-lower
    d=caps[2]
    t=R(e,10)
    p=R(240,m*(m-1))
    a=co
    direct=(d-p+a*fee)**2*(d-t)
    for i,count in enumerate([C(2*m-32,2),(2*m-32)*32,C(32,2)]):
        direct+=count*(t-(i==2))*((i==2)-p-a*(R(i,2)-R(16,m)))**2
    if sq:assert evalrow(-1-bool(lower))==496*(1-p)-sq
    if e:assert evalrow(-1-bool(lower)-bool(sq))==direct
    pos=7+2*(b[0]*2+b[1]+3)
    start=pos
    for u,a in ((0,1),(0,2),(1,0),(1,2)):
        if (u,a)==(1,0) and r!=7:continue
        for d in (2,3):
            for i in range(3):
                right=ratio(u,a,d)*(i!=a)-(i==u)
                assert evalrow(pos)==C(b[i],2*d)*right
                pos+=1
    count=0
    for a,idx in enumerate(i for i,t in enumerate(sizes) if t==8):
        idx+=6
        for u in range(2):
            if u==a or (u,a)==(1,0):continue
            assert sizes[idx]==6
            q=5+sum(v*(v+1)//2 for v in sizes[:idx])
            assert evalrow(q)==ratio(u,a,1)*C(2*m-b[a],2)-C(b[u],2)
            idx+=1
            count+=1
    assert count==3 and pos-start==(24 if r==7 else 18)
    return count+pos-start


import phase64 as P, replayphase64 as W
import gzip,json
from pathlib import Path
KERNEL=P.P
from math import comb,prod
from itertools import combinations_with_replacement,product
Q=R


def check(m,groups,values,coeff,U,H2):
    # Center integer entries before normalizing. F below is sqrt(length)
    # times the test on the unit vector.
    assert sum(groups)==m and len(values)==len(groups)
    org=sum(n*x for n,x in zip(groups,values))
    d=[m*x-org for x in values]
    power=[sum(n*x**j for n,x in zip(groups,d)) for j in range(19)]
    length=power[2]
    assert power[1]==0 and length>0
    T=[]
    for counts in product(*(range(min(n,16)+1) for n in groups[:-1])):
        last=16-sum(counts)
        if not 0<=last<=groups[-1]:continue
        I=counts+(last,)
        mass=prod(comb(n,k) for n,k in zip(groups,I))
        h=sum(k*x for k,x in zip(I,d))
        F=sum(KERNEL[j]*h**j/length**(j//2) for j in range(1,10,2))
        T.append((I,mass,h,F))
    size=comb(m,16)
    assert sum(a for _,a,_,_ in T)==size
    def dot(u,v):return Q(sum(z[1]*i*j for z,i,j in zip(T,u,v)),size)
    H=[z[2] for z in T]
    Y=[z[3] for z in T]
    assert dot(H,H)==Q(16*(m-16),m*(m-1))*length
    directions=[]
    weight=[Q(0)]*3
    for n in range(3):
        for f in combinations_with_replacement(range(len(groups)-1),n):
            z=[prod(I[i] for i in f) for I,*_ in T]
            for basis,w in directions:
                k=dot(z,basis)/w
                z=[a-k*b for a,b in zip(z,basis)]
            w=dot(z,z)
            if not w:continue
            directions.append((z,w))
            weight[n]+=dot(z,Y)**2/(w*length)
    residual=dot(Y,Y)/length-sum(weight)
    corr=dot(Y,H)**2/(length*dot(H,H))
    assert residual>=0 and weight[1]>=corr
    assert weight[0]==weight[2]==0
    delta=corr-residual*Q(15,14)
    def evaluation(q):
        assert all(sum(p)%2==0 for p in q)
        return sum(a*prod(power[j] for j in p)/length**(sum(p)//2) for p,a in q.items())
    result=list(map(evaluation,coeff))
    assert delta==result[0] and (max(x*x for x in d)>P.radius**2*length or result[0]>P.L)
    f=[sum(U[j]*w**j/length**(j//2) for j in range(1,10,2)) for w in H]
    h=[sum(H2[j]*w**j/length**(j//2) for j in range(0,10,2)) for w in H]
    mean=dot(h,[1]*len(h))
    signal=dot(f,H)/length
    first=sum(dot(h,d)**2/v for d,v in directions[1:len(groups)])
    bound=mean**2+signal**2/P.nu-dot(f,f)/length-dot(h,h)
    assert first==0 and [mean,signal,bound]==result[1:]
    return len(T),int(first>0),int(weight[2]>0)



from checkjoint64 import verify

def controls():
    verify()
    data=V.source()
    poly=P.polys()
    assert poly==W.expression()
    cases=[([i,32-i],[1,0]) for i in [1,2,3,16]]
    cases+=[([2,8,22],[6,-7,1]),([1,6,12,13],[14,5,-1,0]),
            ([5,7,9,11],[3,-5,11,2]),([2,3,8,9,10],[1,6,-11,8,2])]
    stats=[check(32,a,b,poly,P.F,P.H) for a,b in cases]
    print('grouped projections',len(stats),*map(sum,zip(*stats)))
    # Controls: too high a threshold on the smaller cube, and failure on the full cube.
    p={k:x*P.radius**(sum(k)-2*len(k)) for k,x in poly[0].items()}
    assert P.certify(p)<317000000
    assert P.certify(poly[0])<316700000
    print('rejected phase bounds',2)
    changes=0
    for reader in [V.check,A.check]:
        for j in range(len(data)):
            changes+=reject(reader,data[:j]+data[j+1:])
        for j in range(1,len(data)):
            bad=data.copy()
            bad[j]=bad[j].copy()
            bad[j][1]+=1
            changes+=reject(reader,bad)
    print('coverage rejected',changes)
    n=ng=nm=nt=ns=nl=0
    with localcontext() as ctx:
        ctx.prec=95
        for i,row in enumerate(data):
            z,a,x,t,lo,v,w,den,idx,mu=row
            ch=list(gaps(7,9,16,v,w))
            assert min(ch)>0
            ng+=len(ch)
            d=[R(*p) for p in w]
            d[2]=R(7967,1024)
            nm+=moves(7,32,R(x,10),d,R(t,10000),R(a,1000),R(33,50),R(lo,100))
            ns+=bool(lo);nl+=bool(a)
            if x:nt+=trial(7,32,R(x,10),R(33,50))
            for j in (0,5,-1):
                bad=mu.copy()
                bad[j]+=1
                for fn in [V.read,A.read]:n+=reject(fn,row[:-1]+[bad])
    print('paired, moves, caps, shifts, square, purity',nt,nm,ng,len(data)-2,ns,nl)
    print('multipliers rejected',n)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    controls()
