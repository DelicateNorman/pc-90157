"""Check the simultaneous comparison on paired and decomposable examples."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as R
from itertools import combinations
from math import prod, comb as C
from pathlib import Path
import gzip
import json
import verifykernel32 as V
import replaykernel32 as A


def gaps(r,k,l,u,w):
    m=k+l+r
    sigma,*values=[D(v)/(m if r==8 else 10**9) for v in u]
    ks=(r,k,l)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    if r<8:yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    if r<8:yield sigma-x
    for i,q in enumerate(ks):
        eta=values[i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        if r<8:yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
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
    except AssertionError:return 1
    raise AssertionError('accepted a corruption')


def trial(r,m,edge):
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
    rows,sizes=V.system(r,m,R(edge,10),caps,'-')
    x={k:coord(k) for k in set().union(*rows)}
    res=[sum(x[k]*a for k,a in row.items()) for row in rows]
    off=5
    assert res[-1]==0
    assert res[:off+2]==[0]*(off+1)+[1]
    if r==8:assert res[7]==0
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

def moves(r,m,e,caps,b0):
    # Disjoint determinants in the three positions. These test the
    # coefficients; these examples are not maximizing states.
    j=(r,16-r,m-16)
    b=[2*q for q in j]
    rows,sizes=V.system(r,m,R(e,10),caps,b0)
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
            assert x+y==16 and x in range(4,9)
            return c
        if a==2:assert x+y==16-d
        else:assert x<=3
        if j[u]-d==1:
            assert u==0 and d==3
            return caps[3-u-a]*R(C(m,r),C(16,r)*C(m-j[1],r))
        return c
    if r==8:assert evalrow(7)==-1
    if b0 in 'PQABCDEFGHI':
        assert evalrow(-1)==32-R(512,m)-R(V.cases[b0][1],1000)
    if r>=7 and b0!='A':
        a=R(33,50)
        p=R(8,69)
        d=caps[2]
        x=R(e,10)
        t=R(2,125) if b0 in 'QR' else R(23,1000) if b0=='P' else R(13,500)
        direct=(d-p+a*t)**2*(d-x)
        for i,count in enumerate([C(60,2),60*32,C(32,2)]):
            direct+=count*(x-(i==2))*((i==2)-p-a*(R(i,2)-R(16,46)))**2
        assert evalrow(-1-bool(V.cases[b0][1]))==direct
    pos=7+(r==8)+2*(b[0]*2+b[1]+3)
    start=pos
    for u,a in ((0,1),(0,2),(1,0),(1,2)):
        for d in (2,3):
            for i in range(3):
                right=ratio(u,a,d)*(i!=a)-(i==u)
                assert evalrow(pos)==C(b[i],2*d)*right
                pos+=1
    count=0
    for a,idx in enumerate(i for i,t in enumerate(sizes) if t==8):
        idx+=6
        for u in range(2):
            if u==a:continue
            assert sizes[idx]==6
            q=5+sum(v*(v+1)//2 for v in sizes[:idx])
            assert evalrow(q)==ratio(u,a,1)*C(2*m-b[a],2)-C(b[u],2)
            idx+=1
            count+=1
    assert count==4 and pos-start==24
    return count+pos-start


def corrupt(rec):
    b,r,m,e,v,w,d,idx,y=rec
    n=0
    for method in (V.check,A.replay):
        n+=reject(method,rec[:-3]+[d+1,idx,y])
        n+=reject(method,rec[:-1]+[[-x for x in y]])
        n+=reject(method,rec[:-2]+[[0]+idx[1:],y])
        n+=reject(method,[b,r,51]+rec[3:])
        if r>=7:
            n+=reject(method,rec[:4]+[v[:3]+[v[3]+1000000]]+rec[5:])
            n+=reject(method,[dict(zip('PQRABCDEFGHIJ','QRPBCDEFGHIJA'))[b]]+rec[1:])
            n+=reject(method,rec[:-1]+[y[:-1]])
        for i in (0,5,7,-2,-1):
            q=y.copy()
            q[i]+=1
            n+=reject(method,rec[:-1]+[q])
    return n


def boundary(ends):
    m=46
    maximum=32*(1-R(16,m))
    cases=[(R(c,1000),i,i+1) for i,c in enumerate(ends)]
    cuts=[maximum]+[x for x,_,_ in cases]+[0]
    for i,(x,a,b) in enumerate(cases):
        for j in (-1,0,1):
            # Squared probability of the determinant component.
            t=x/maximum+R(j,10**12)
            assert 0<t<1
            Delta=t*(32*(1-R(16,m))**2+60*R(16,m)**2)
            admissible=[k for k in range(len(ends)+1) if cuts[k]>=Delta>=cuts[k+1]]
            assert admissible==([a,b] if j==0 else [a] if j==1 else [b])
    return 3*len(cases)


def local(seed):
    from integer import indices,wedge,adjoint,mult,add,scale,inner,norm
    from random import Random
    rng=Random(seed)
    m=6
    k=3
    a=R(3,5)
    P=3
    v={12:(0,R(4,5))}
    g={P:(a,0),**v}
    V={i:(rng.randint(1,6),rng.randint(-5,5)) for i in indices(2*k)}
    Z=adjoint({P:(1,0)},V)
    Y={i:x for i,x in V.items() if not i&P}
    S={i:x for i,x in V.items() if (i&P).bit_count()==1}
    f=norm(V)
    z=R(norm(Z),f)
    p=z+R(norm(S),2*f)
    assert norm(g)==1 and z<p<1
    U=adjoint(g,V)
    c=inner(Z,U)[0]/f
    prod=wedge(v,Z)
    assert c-a*z==inner(prod,Y)[0]/f!=0
    assert c-a*z!=inner(Z,adjoint(v,Y,True))[0]/f
    B=adjoint(v,Z)
    assert adjoint({P:(1,0)},U)==B
    t=1-R(2,m-k+1)
    assert norm(prod)<=(1-a*a)*norm(Z)+t*norm(B)
    assert (c-a*z)**2/(1-p)+t*c**2/p<=(1-a*a)*p+t*norm(U)/f
    return 1


def phase():
    # In the unnormalized paired powers the coefficients for fixed
    # outside pair subsets are integers. Average independent signs.
    from integer import add,scale,mult,conj
    def abs2(z):return mult(z,conj(z))[0]
    def test(d):
        n=46-d
        a={i:(i+1,3-i) for i in range(1<<d)}
        P={i:scale(z,C(n,16-i.bit_count())) for i,z in a.items()}
        total=0
        for pos in range(1<<d):
            s=(0,0)
            for i,w in P.items():s=add(s,scale(w,(-1)**((pos&i).bit_count())))
            total+=abs2(s)
        assert total==(1<<d)*sum(abs2(w) for w in P.values())
        M=[sum(abs2(w) for i,w in P.items() if i.bit_count()==j) for j in range(d+1)]
        cost=sum(M[j] for j in {0,1,d} if j<=d)
        assert (1<<d)*cost<=total
        if d==0:assert (1<<d)*(cost+M[0])>total
        if d==1:assert (1<<d)*(cost+M[1])>total
        return 1<<d
    return sum(map(test,range(10)))


def divided():
    from integer import adjoint,inner,norm,plus
    count=0
    for b in (2,3):
        m=8
        n=m-b
        pairs=[3<<(2*j) for j in range(m)]
        y=R(7,20)
        omega={x:(1 if j<n else y,0) for j,x in enumerate(pairs)}
        for u in range(n+1):
            for v in range(b+1):
                if (u+v)%2 or u+v>6:continue
                r=(6-u-v)//2
                if r>n-u:continue
                seed=sum(1<<(2*j) for j in [*range(u),*range(n,n+v)])
                W={}
                Z={}
                expect=R(0)
                total=0
                coeff={}
                for j in range(min(r,b-v)+1):
                    X={seed+sum(I)+sum(J):(1,0) for I in combinations(pairs[u:n],r-j)
                       for J in combinations(pairs[n+v:],j)}
                    mass=C(n-u,r-j)*C(b-v,j)
                    assert norm(X)==mass
                    c=coeff[j]=(j+1,2*j-1)
                    for i in X:plus(Z,i,c)
                    sq=sum(k*k for k in c)
                    total+=mass*sq
                    expect+=mass*sq*((r-j)*(n-u-r+j+1)+y*y*j*(b-v-j+1))
                    if j:
                        dot=sum(h*k for h,k in zip(c,coeff[j-1]))
                        expect+=2*y*mass*j*(n-u-r+j)*dot
                    if u==v==0:
                        W.update(X)
                    count+=1
                assert norm(Z)==total
                assert norm(adjoint(omega,Z))==expect
                if W:
                    assert norm(W)==C(m,3)
                    assert inner(W,Z)==tuple(sum(c[t]*C(n,3-j)*C(b,j) for j,c in coeff.items()) for t in (0,1))
    return count


def badprices():
    from kernelbound32 import price
    from replaykernelbound32 import gram
    data=json.loads(Path(__file__).with_name('price46.json').read_text())
    count=0
    for row in data:
        b,i,a,*c,U=row
        for test in (price,gram):
            count+=reject(test,[b,i,a,*c,U-100000])
            count+=reject(test,[b,i,a,-1,*c[1:],U])
            count+=reject(test,[b,20,a,*c,U])
    return count


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print('sign patterns, divided powers, rejected prices',phase(),divided(),badprices())
    print('complex tests, boundary checks',sum(local(i) for i in range(10)),boundary([720,360])+boundary([1200,450,350,305,260,235,210,180,145]))

    with localcontext() as ctx:
        ctx.prec=95
        data=V.records()
        trials=moves_checked=tests=0
        count=reject(V.cover,data[:-1])+reject(V.cover,data[1:]+data[-1:])
        for rec in data:
            b,r,m,e,v,w,*_=rec
            checks=list(gaps(r,16-r,m-16,v,w))
            assert min(checks)>0
            tests+=len(checks)
            caps=V.limits(r,m,b,v,w)
            trials+=trial(r,m,e)
            moves_checked+=moves(r,m,e,caps,b)
            count+=corrupt(rec)
        print('ordinary entries, determinant checks, cap differences, corruptions',trials,moves_checked,tests,count)
