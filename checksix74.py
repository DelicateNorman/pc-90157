"""Check altered records, trial spectra, projection coefficients and interval endpoints."""
from decimal import localcontext
from fractions import Fraction as R
import verifysix74 as V
import replaysix74 as A
from checkunequal32 import trial,moves,gaps,reject
from checkshortpower32 import check
from shortpower32 import expand,KERNEL,certificate
from replayshortpower32 import COEF,expression,positive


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

    p=expand(KERNEL,37)
    assert p==expression(COEF,37)
    cases=[([i,37-i],[1,0]) for i in [1,2,3,18]]
    cases+=[([2,8,27],[6,-7,1]),([1,6,12,18],[14,5,-1,0]),
            ([5,7,9,16],[3,-5,11,2]),([2,3,8,9,15],[1,6,-11,8,2])]
    stats=[check(37,g,x,p) for g,x in cases]
    print('contrasts',len(cases),len(p),*map(sum,zip(*stats)))
    p[()]-=R(1,50)
    print('rejected perturbed polynomials',reject(certificate,p)+reject(positive,p))
    from fractions import Fraction as Q
    for m,z,h,e,lower,t,*_ in data[-1:]:
        high=h+15
        assert reject(V.bare,z,high)==1
        assert reject(A.profiles,37,16-Q(240*37+high,37**2),Q(z,1000))==1
    print('rejected stronger caps',2)
