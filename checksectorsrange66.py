"""Cross-reconstruction, calibration, and refusal of invalid sector records."""
import sectorsrange66 as P, replaysectorsrange66 as A
from math import comb as C, prod
from pathlib import Path
from fractions import Fraction as F
import json,gzip
def tables(m,b):
    s,rows=A.weights(m,b)
    U,x,y=P.coeff(m,b)
    gap=[]
    assert len(rows)==sum(len(r) for r in U)
    B={(i,j,p):v for p,r in enumerate(U) for i,j,v in r}
    for i,j,p,v in rows:
        gap.append(abs(B.pop((i,j,p))-v))
    assert not B and max(gap)<F(3,10**18)
    # Sector counts for an aligned paired trial. Compare squared contributions
    # with the probability of the outside split, conditional on the target subset.
    n=m-b
    def prob(r,w):
        return F(C(b,w)*C(n,r-w),C(m,r))
    tests=0
    for pos,row in enumerate(U):
        m0=len(U)//2
        long=pos>=m0
        l=pos%m0
        if l>b:continue
        for i,j,v in row:
            left=s[i];right=s[j]
            assert not left[0] and left[2]==right[2] and right[0]!=long
            w=left[1]//2;t=right[1]//2
            if long:assert left[1]+right[1]==2*l
            else:assert left[1]+2*l==right[1]
            if left[2]:continue
            freq=prob(8,w)*prob(8 if long else 16,t)
            if long:
                p=F(C(l,w)*C(16-l,8-w),C(16,8))
            else:
                p=F(C(b-l,w)*C(m-8-b+l,8-w),C(m-8,8))
            expected=p*p*prob(16 if long else 8,l)
            assert 0<=v*v*freq-expected<F(1,10**16)
            tests+=1
    print('coefficients',m,b,len(rows),tests)

def control(record):
    m,b,p,t,nodes=record
    def reject(data):
        for reader in [lambda x:P.check(x),lambda x:A.replay(*x)]:
            try:reader(data)
            except (AssertionError,IndexError,StopIteration):pass
            else:raise AssertionError('accepted invalid record')
        return 2
    z=0
    for K in [nodes[:5],nodes[1:5],[[0,0]]+nodes[1:],[[0,10**8]]+nodes[1:]]:
        z+=reject([m,b,p,t,K])
    # Alter both a contradiction of feasibility and a bound on a feasible cell.
    for typ in (0,1):
        k=next(j for j,r in enumerate(nodes) if len(r)>2 and r[0]==typ)
        off=14 if b==3 else 4
        for i,c in [(off,10**45),(off,-10**45),(off+3,-1),(off-2,0)]:
            B=nodes.copy();B[k]=B[k].copy();B[k][i]=c
            z+=reject([m,b,p,t,B])
    z+=reject([m,b,p,t-1,nodes])
    return z

"""Finite controls for the first two coefficients. Exact rational arithmetic."""
from fractions import Fraction as F
from itertools import product
from math import comb
def mul(x,y):
    a,b=x;c,d=y
    return (a*c-b*d,a*d+b*c)
def phase(n):
    # An explicit chained distribution with rotations 3/5 and 4/5,
    # evaluated by subset multiplication without recursive integration.
    A,B=F(3,5),F(4,5)
    target=[A*B**j for j in range(n-1)]+[B**(n-1)]
    assert sum(t*t for t in target)==1
    avg=[[0,0] for _ in range(2**n)]
    for eps in product((-1,1),repeat=n-1):
        q=(1,0);xs=[]
        for e in eps:
            xs.append(mul(q,(A,e*B)))
            q=mul(q,(B,e*A))
        xs.append(q)
        vals=[(1,0)]
        for x in xs:
            assert sum(t*t for t in x)==1
            vals.extend([mul(z,x) for z in vals])
        for row,(a,b) in zip(avg,vals,strict=True):
            row[0]+=a;row[1]+=b
    for j,(x,y) in enumerate(avg):
        t=1 if j==0 else target[j.bit_length()-1] if j.bit_count()==1 else 0
        assert y==0 and x==2**(n-1)*t
    return len(avg)

def sharp():
    count=0
    # Unit-circle samples, with the first angle attaining the optimum.
    for a,u,v,c,M in [(F(1),F(10,9),F(40,51),-F(8,17),F(17,9)+F(32,51)),
                      (0,2,3,0,5),(1,0,4,0,5),(1,4,0,0,5),(0,0,0,0,0)]:
        seen=False
        for i in range(-200,201):
            t=F(i,200)
            x=a*a+u*u+2*a*u*t
            y=v*v+c*c+2*v*c*t
            z=M*M-x-y
            assert x>=0 and y>=0 and z>=0 and z*z>=4*x*y
            if z*z==4*x*y:seen=True
            count+=1
        assert seen
    return count

def mixed():
    # C1=e12, C2=e1345. Initially phases on 12,34,56 miss C2.
    # Rotate e2 and e3; use the second whole pair e4,e5.
    def wedge(p,q):
        out={}
        for I,a in p.items():
            for J,b in q.items():
                if set(I)&set(J):continue
                sign=(-1)**sum(i>j for i in I for j in J)
                t=tuple(sorted(I+J))
                out[t]=out.get(t,0)+a*b*sign
        return out
    for t in [F(0),F(1,11),F(1,2),F(2,3)]:
        u=(1-t*t)/(1+t*t)
        v=2*t/(1+t*t)
        p={(1,2):u,(1,3):v,(4,5):1,(3,6):u,(2,6):-v}
        h=wedge(p,p)
        assert p[1,2]+h[1,3,4,5]/2==u+v
        assert (u+v>1)==(t>0)
    return 4

def normalize():
    count=0
    for m in range(1,45):
        for b in range(1,m+1):
            for r in range(m+1):
                assert sum(comb(b,j)*comb(m-b,r-j) for j in range(min(b,r)+1))==comb(m,r)
                count+=1
    return count
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for m,b,*_ in P.LIST:tables(m,b)
    print('moments',sum(phase(n) for n in range(1,9)))
    print('two coefficients',sharp(),'rotations',mixed(),'normalizations',normalize())
    for r in P.records():
        print('sector changes rejected',*r[:4],control(r))
