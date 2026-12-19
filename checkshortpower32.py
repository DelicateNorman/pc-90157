"""Independent slice projections by direct grouped counts and orthogonalization."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement,product
from math import comb,prod
import shortpower32 as A
import replayshortpower32 as B


def check(m,groups,values,coeff):
    # Center integer entries before normalizing. F below is sqrt(length)
    # times the test on the unit vector.
    assert sum(groups)==m and len(values)==len(groups)
    org=sum(n*x for n,x in zip(groups,values))
    d=[m*x-org for x in values]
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
    delta=corr-10*weight[0]-Q(5*m,m-12)*weight[2]-Q(5*m,7*m-36)*residual
    assert all(sum(p)%2==0 for p in coeff)
    result=sum(a*prod(power[j] for j in p)/length**(sum(p)//2) for p,a in coeff.items())
    assert delta==result and result>Q(153,500)
    return len(T),int(min(*weight,residual,weight[1]-corr)>0)


def reject(fn,x):
    try:fn(x)
    except AssertionError:return 1
    raise AssertionError('corruption passed')


def boundaries():
    # Mix the paired state with a determinant with four singles and
    # 14 full pairs. One-body cross terms vanish (even at m=28).
    from verifyunequal32 import records,cover
    data=records()
    upper=cover(data)
    tests=0
    for r,m in sorted(set(tuple(row[:2]) for row in data)):
        mx=32*(1-Q(16,m))
        cases=[(Q(row[5],1000),u if u is not None else mx)
               for row,u in zip(data,upper) if row[:2]==[r,m]]
        assert cases[0][1]==mx and cases[-1][0]==0
        for i,(a,b) in enumerate(cases[:-1]):
            assert 0<a<b<=mx
            for j in (-1,0,1):
                square=a/mx+Q(j,10**12)
                delta=square*(32*(1-Q(16,m))**2+(2*m-32)*Q(16,m)**2)
                assert 0<square<1
                good=[l for l,(u,v) in enumerate(cases) if u<=delta<=v]
                assert good==([i,i+1] if j==0 else [i] if j==1 else [i+1])
                tests+=1
    return tests


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    from replaypowerkernel32 import positive
    import replaypowerkernel32
    print('endpoint tests',boundaries())
    assert A.KERNEL==[Q(x,B.DEN) for x in B.COEF]
    count=0
    for m in range(41,46):
        p={k:x for k,x in A.expand(A.KERNEL,m).items() if x}
        assert p==B.expression(B.COEF,m)
        tests=[([i,m-i],[1,0]) for i in [1,2,3,m//2]]
        tests+=[([2,8,m-10],[6,-7,1]),([1,6,12,m-19],[14,5,-1,0]),
                ([5,7,9,m-21],[3,-5,11,2]),([2,3,8,9,m-22],[1,6,-11,8,2])]
        stats=[check(m,g,v,p) for g,v in tests]
        assert sum(w for n,w in stats)>=3
        print('direct',m,len(p),len(tests),*map(sum,zip(*stats)))
        if m in (41,45):
            q=p.copy()
            q[()]-=Q(1,50)
            count+=reject(A.certificate,q)+reject(positive,q)
    for i in (1,5,11):
        bad=B.COEF.copy()
        bad[i]=-bad[i]
        count+=reject(replaypowerkernel32.approximate,bad)+reject(A.sine,[Q(x,B.DEN) for x in bad])
    print('polynomial rejections',count)
