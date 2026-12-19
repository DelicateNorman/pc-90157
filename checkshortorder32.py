"""Check the order of the 24 new cuts given the proved earlier ranges."""
from math import comb as C,factorial as F,prod
from fractions import Fraction as R
from verifyunequal32 import records

if not __debug__:raise RuntimeError('enable assertions')
data=records()
old={(m,r) for m in range(17,46) for r in range(1,9)
        if m<=27 or r<=4 or (r==5 and m>=33) or (r==6 and m>=42)}
def paired(j):
    m=sum(j)
    return R(prod(F(m-x) for x in j),F(m)*prod(F(x) for x in j))
n=ex=0
for r,m in sorted(set((r,m) for r,m,*_ in data)):
    assert (m,r) not in old
    q=r,16-r,m-16
    assert list(q)==sorted(q) and 16-r<=min(m-16,16)
    assert paired(q)==R(C(16,r)*C(m-16+r,r),C(m,r))
    for a in range(3):
        for l in (2,3):
            # higher removal cap: test against a unit form of degree 2l
            j=(l,q[a],m-l-q[a])
            assert min(j)<=3 and min(j)>0
            assert paired(j)==R(C(m-q[a],l)*C(q[a]+l,l),C(m,l))
    for src,dest in ((0,1),(0,2),(1,2),(1,0)):
        for l in (1,2,3):
            if (src,dest)==(1,0) and (r<7 or l==1):continue
            q2=[k+l*((i==dest)-(i==src)) for i,k in enumerate(q)]
            assert min(q2)>0 and paired(q2)/paired(q)==R(C(q[src],l)*C(m-q[src]+l,l),C(q[dest]+l,l)*C(m-q[dest],l))
            if q2[0]+q2[1]>15:
                cut=min(q2[:2])
                if cut==r:
                    assert q2==[q[1],q[0],q[2]]
                    ex+=1
                else:assert (m,cut) in old
            n+=1
    old.add((m,r))
assert all((m,r) in old for m in range(17,46) for r in range(1,7))
print('verified comparisons, reflections, earlier and new pairs',n,ex,len(old))
print('remaining',[(r,[m for m in range(17,46) if (m,r) not in old]) for r in (7,8)])
