"""Check altered records, trial spectra, projection coefficients and interval endpoints."""
from decimal import localcontext
from fractions import Fraction as R
import verifynine62 as V
import replaynine62 as A
from checkunequal32 import trial,moves,gaps,reject
from nearphase62 import expand,KERNEL,certificate,sine
from replaynearphase62 import COEF,expression,positive,approximate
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
    c=Q(27,25) if m==30 else Q(1073,1000)
    delta=corr-10*weight[0]-weight[2]/(c*(m-2)/m-1)-residual/(c*(2*m-6)/m-1)
    assert all(sum(p)%2==0 for p in coeff)
    result=sum(a*prod(power[j] for j in p)/length**(sum(p)//2) for p,a in coeff.items())
    assert delta==result and result>Q(153,500)
    return len(T),int(min(*weight,residual,weight[1]-corr)>0)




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

    corrupt=0
    for m in (30,31):
        p=expand(KERNEL,m)
        assert p==expression(COEF,m)
        cases=[([i,m-i],[1,0]) for i in [1,2,3,m//2]]
        cases+=[([2,8,m-10],[6,-7,1]),([1,6,12,m-19],[14,5,-1,0]),
                ([5,7,9,m-21],[3,-5,11,2]),([2,3,8,9,m-22],[1,6,-11,8,2])]
        stats=[check(m,g,x,p) for g,x in cases]
        print('contrasts',m,len(cases),len(p),*map(sum,zip(*stats)))
        p[()]-=R(1,25)
        corrupt+=reject(certificate,p)+reject(positive,p)
    print('rejected perturbed projection polynomials',corrupt)
    g=COEF.copy()
    g[1]+=10**11
    assert reject(approximate,g)+reject(sine,[Q(x,10**13) for x in g])==2
    print('rejected perturbed sine tests',2)
