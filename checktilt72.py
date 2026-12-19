"""Check altered records, trial spectra, projection coefficients and interval endpoints."""
from decimal import localcontext
from fractions import Fraction as R
import verifytilt72 as V
import replaytilt72 as A
from checkunequal32 import trial,moves,gaps,reject
import tiltpoly72 as P
import replaytiltpoly72 as W
KERNEL=P.P
from math import comb,prod
from itertools import combinations_with_replacement,product
Q=R


def check(m,groups,values,coeff):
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
    delta=corr-25*weight[0]-weight[2]*Q(3600,89)-residual*Q(1200,1187)
    def evaluation(q):
        assert all(sum(p)%2==0 for p in q)
        return sum(a*prod(power[j] for j in p)/length**(sum(p)//2) for p,a in q.items())
    result=list(map(evaluation,coeff))
    assert delta==result[0] and result[0]>P.L
    f=[sum(P.F[j]*w**j/length**(j//2) for j in range(1,10,2)) for w in H]
    h=[sum(P.H[j]*w**j/length**(j//2) for j in range(0,10,2)) for w in H]
    mean=dot(h,[1]*len(h))
    signal=dot(f,H)/length
    first=sum(dot(h,d)**2/v for d,v in directions[1:len(groups)])
    bound=mean**2+signal**2/P.VAR-29*first-dot(f,f)/length-dot(h,h)
    assert [mean,signal,bound]==result[1:]
    return len(T),int(first>0),int(weight[2]>0)


def negative(i,row):
    m,z,h,e,a,t,v,w,d,idx,y=row
    n=0
    bad=y.copy()
    bad[(0,5,7,-1,-2)[i%5]]+=1
    for f in (V.verify,A.replay):
        n+=reject(f,row[:-1]+[bad])
        if z==0 or not a:
            for rec in [row[:-1]+[y[:-1]],row[:-1]+[[-x for x in y]],
                        row[:-3]+[d+1,idx,y],row[:3]+[99]+row[4:],
                        row[:6]+[v[:3]+[10**9]]+row[7:],
                        row[:5]+[1]+row[6:]]:
                n+=reject(f,rec)
    return n


def boundary(data,m):
    T=[32*(1-R(16,m))]+[R(row[4],1000) for row in data if row[0]==m]
    for i,x in enumerate(T[1:-1],1):
        for k in (-1,0,1):
            e=x/T[0]+R(k,10**12)
            delta=e*(32*(1-R(16,m))**2+(2*m-32)*R(16,m)**2)
            assert 0<e<1
            hit=[j for j in range(len(T)-1) if T[j+1]<=delta<=T[j]]
            assert hit==([i-1,i] if k==0 else [i-1] if k==1 else [i])
    return 3*(len(T)-2)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=V.records()
    V.cover(data)
    A.cover(data)
    with localcontext() as ctx:
        ctx.prec=95
        nq=trials=nchecks=branches=0
        for m,z,h,e,a,t,v,w,*_ in data:
            caps=[R(*k) for k in w]
            if h:caps[2]=16-R(240*m+h,m*m)
            u=list(gaps(7,9,m-16,v,w))
            assert min(u)>0
            nq+=len(u)
            trials+=trial(7,m,R(e,10))
            nchecks+=moves(7,m,R(e,10),caps,R(t,10000),R(a,1000))
            branches+=bool(a)
        print('paired, moves, shifted, purity, cap checks',trials,nchecks,len(data),branches,nq)
    print('boundaries',sum(boundary(data,m) for m in V.params))
    neg=0
    for f in (V.cover,A.cover):
        wrong=[r.copy() for r in data]
        wrong[1][1]-=1
        neg+=reject(f,wrong)+reject(f,data[:-1])+reject(f,data[1:]+data[:1])
    for i,rec in enumerate(data):neg+=negative(i,rec)
    print('records and coverage rejected',neg)

    p=P.polys()
    q=W.expression()
    assert all({a:b for a,b in s.items() if b}==t for s,t in zip(p,q,strict=True))
    cases=[([i,36-i],[1,0]) for i in [1,2,3,18]]
    cases+=[([2,8,26],[6,-7,1]),([1,6,12,17],[14,5,-1,0]),
            ([5,7,9,15],[3,-5,11,2]),([2,3,8,9,14],[1,6,-11,8,2])]
    stats=[check(36,g,x,p) for g,x in cases]
    print('contrasts',len(cases),*map(sum,zip(*stats)))
    n=0
    for f,y in zip(p,[P.L,Q(9274,10000),Q(17936,100000),-Q(96,10000)],strict=True):
        bad=f.copy()
        bad[()]-=Q(1,25)
        assert P.certify(bad)<y*10**9
        n+=1+reject(W.sign,bad,y)
    print('failed polynomial thresholds',n)
    z,h=data[-1][1:3]
    assert reject(V.bare,z,h+20)==1
    assert reject(A.profiles,36,16-Q(240*36+h+20,36**2),Q(z,1000))==1
    print('rejected stronger caps',2)
