"""Independent slice projections by direct grouped counts and orthogonalization."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from math import comb,prod
import powerkernel32 as A
import replaypowerkernel32 as B


def check(groups,values,coeff):
    # Center integer entries before normalizing. F below is sqrt(length)
    # times the test on the unit vector.
    assert sum(groups)==46 and len(values)==len(groups)
    org=sum(n*x for n,x in zip(groups,values))
    d=[46*x-org for x in values]
    power=[sum(n*x**j for n,x in zip(groups,d)) for j in range(23)]
    length=power[2]
    assert power[1]==0 and length>0
    T=[]
    for counts in product(*(range(min(n,16)+1) for n in groups[:-1])):
        last=16-sum(counts)
        if not 0<=last<=groups[-1]:continue
        I=counts+(last,)
        mass=prod(comb(n,k) for n,k in zip(groups,I))
        h=sum(k*x for k,x in zip(I,d))
        F=sum(A.KERNEL[j]*h**j/length**(j//2) for j in range(1,12,2))
        T.append((I,mass,h,F))
    size=comb(46,16)
    assert sum(a for _,a,_,_ in T)==size
    def dot(u,v):return Q(sum(z[1]*i*j for z,i,j in zip(T,u,v)),size)
    H=[z[2] for z in T]
    Y=[z[3] for z in T]
    assert dot(H,H)==Q(16,69)*length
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
    delta=corr-10*weight[0]-Q(115,17)*weight[2]-Q(115,143)*residual
    assert all(sum(p)%2==0 for p in coeff)
    result=sum(a*prod(power[j] for j in p)/length**(sum(p)//2) for p,a in coeff.items())
    assert delta==result and result>Q(597,2000)
    return len(T),int(min(*weight,residual,weight[1]-corr)>0)


def reject(fn,x):
    try:fn(x)
    except AssertionError:return 1
    raise AssertionError('corruption passed')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    assert A.KERNEL==[Q(x,B.DEN) for x in B.COEF]
    p={key:x for key,x in A.expand(A.KERNEL).items() if x}
    assert p==B.expression(B.COEF)
    tests=[([i,46-i],[1,0]) for i in [1,2,3,23]]
    tests+= [([2,8,36],[6,-7,1]),([1,6,12,27],[14,5,-1,0]),
             ([5,7,9,25],[3,-5,11,2]),([2,3,8,9,24],[1,6,-11,8,2])]
    stats=[check(g,v,p) for g,v in tests]
    assert sum(w for n,w in stats)>=3
    print('terms, contrasts, count tuples, fully nonzero',len(p),len(tests),*map(sum,zip(*stats)))
    q=p.copy()
    q[()]-=Q(1,100)
    count=reject(A.certificate,q)+reject(B.positive,q)
    for i in (1,5,11):
        bad=B.COEF.copy()
        bad[i]=-bad[i]
        count+=reject(B.approximate,bad)+reject(A.sine,[Q(x,B.DEN) for x in bad])
    print('polynomial rejections',count)
