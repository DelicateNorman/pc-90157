"""Trial and perturbation controls for (7,9,24)."""
from decimal import localcontext
from fractions import Fraction as R
import verifycovar32 as V
import replaycovar32 as A
from checkunequal32 import trial,moves,gaps,reject
from checkshortpower32 import check
from shortpower32 import expand,KERNEL,certificate
from replayshortpower32 import COEF,expression,positive

def negative(i,row,upper):
    n=0
    r,m,b,h,e,a,t,v,w,d,idx,y=row
    wrong=y.copy()
    wrong[(0,5,7,-1,-2)[i%5]]+=1
    for f in (V.check,A.replay):
        n+=reject(f,row[:-1]+[wrong],upper)
        if i%6==0:
            for rec in (row[:-1]+[y[:-1]],row[:-1]+[[-x for x in y]],
                        row[:-3]+[d+1,idx,y],row[:4]+[15]+row[5:],
                        row[:7]+[v[:3]+[10**9]]+row[8:]):
                n+=reject(f,rec,upper)
        if h:n+=reject(f,row[:3]+[h+600]+row[4:],upper)
    return n


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=V.records()
    hi=V.cover(data)
    assert A.cover(data)==hi
    with localcontext() as ctx:
        ctx.prec=95
        tests=trials=nchecks=branches=0
        for i,rec in enumerate(data):
            r,m,b,h,e,a,t,v,w,*_=rec
            caps=V.parameters(r,16-r,m-16,v,w)[0]
            if h:caps[2]=16-R(240*m+h,m*m)
            u=list(gaps(r,16-r,m-16,v,w))
            assert min(u)>0
            tests+=len(u)
            trials+=trial(r,m,R(e,10))
            nchecks+=moves(r,m,R(e,10),caps,R(t,10000),R(a,1000))
            branches+=bool(a)
        print('paired, moves, shifted, purity, cap checks',trials,nchecks,len(data),branches,tests)
    neg=0
    for f in (V.cover,A.cover):
        neg+=reject(f,data[1:])+reject(f,data[:-1]+data[:1])
    for i,rec in enumerate(data):
        neg+=negative(i,rec,hi[i])
    print('rejections',neg)
    for f in (V.check,A.replay):
        for i in (0,3,6):
            a=data[i].copy()
            a[6]=0
            neg+=reject(f,a,hi[i])
    print('including shift cost',neg)
    p=expand(KERNEL,40)
    assert p==expression(COEF,40)
    cases=[([i,40-i],[1,0]) for i in [1,2,3,20]]
    cases+=[([2,8,30],[6,-7,1]),([1,6,12,21],[14,5,-1,0]),
            ([5,7,9,19],[3,-5,11,2]),([2,3,8,9,18],[1,6,-11,8,2])]
    stats=[check(40,g,x,p) for g,x in cases]
    p[()]-=R(1,50)
    print('projections',len(cases),*map(sum,zip(*stats)),'rejections',
          reject(positive,p)+reject(certificate,p))
    cuts=[R(u[5],1000) for u in data]
    for i,a in enumerate(cuts[:-1]):
        for j in (-1,0,1):
            y=a+R(j,10**10)
            hit=[k for k,z in enumerate(cuts) if z<=y and (not k or y<=cuts[k-1])]
            assert hit==([i,i+1] if not j else [i] if j==1 else [i+1])
    print('boundary probes',3*(len(cuts)-1))
