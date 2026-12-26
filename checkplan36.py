"""Scope, order of the comparisons and price checks."""
from itertools import permutations
from math import comb,factorial
from fractions import Fraction as Q
from prices36 import triples,plans,params60,vals,table
from verifycuts36 import permitted
from replayproducts36 import estimate
from checkrange66 import reject

def value(t):
    f=Q(1,factorial(30))
    for i in t:f*=Q(factorial(30-i),factorial(i))
    return f

def scope():
    allj=set()
    for k in range(1,18):
        t=tuple(sorted((k,18-k,12)))
        assert value(t)==Q(comb(18,k)*comb(12+k,k),comb(30,k))
        allj.add(t)
    def earlier(t):
        return sum(t[:2])<=17
    assert allj==set(triples)|{t for t in allj if earlier(t)}
    known=set()
    for t in triples:
        assert t not in known and not earlier(t)
        if t[0]<9:assert earlier(tuple(sorted((t[0],t[0],30-2*t[0]))))
        for i in t:
            for d in [2,3]:assert earlier(tuple(sorted((d,i,30-d-i))))
        counts=[]
        for q in [1,2,3]:
            count=0
            for s,h in permutations(range(3),2):
                a=list(t)
                ratio=Q(1)
                for _ in range(q):
                    ratio*=Q(a[s]*(31-a[s]),(a[h]+1)*(30-a[h]))
                    a[s]-=1
                    a[h]+=1
                u=tuple(sorted(a))
                assert ratio*value(t)==value(u)
                assert permitted(t,s,h,q)==(earlier(u) or u in known or u==t)
                count+=permitted(t,s,h,q)
            counts.append(count)
        print(t,value(t),counts)
        known.add(t)

def chain(index,branches):
    proven=set()
    closed=False
    for branch in branches:
        assert not closed
        tests=[]
        for i,t,z in branch:
            assert 2*triples[index][i]==vals(t)[0]
            if z==-1:
                assert (i,t,0) in proven and (i,t,1) in proven
            else:
                assert z in (0,1)
                tests.append((i,t,z))
        assert len(tests)<=1
        if tests:proven.add(tests[0])
        else:closed=True
    assert closed

def main():
    scope()
    wrong=0
    for i,b in enumerate(plans):
        chain(i,b)
        for k in range(len(b)):
            wrong+=reject(chain,i,b[:k]+b[k+1:])
    assert len(table)==28
    for i in range(len(table)):
        wrong+=reject(estimate,i,-2000)
        p,h,K,V,R,L,M,a,b,c,S,m,u,v,x,y,e,d,q,s,tol,w,z,D=vals(i)
        *_,gain,cost,pen,cv,cr=params60(i)
        A=9*(y*(58-p))**2/(4*56**2*d)
        B=(y*(3192-(p-1)*(p-2)))**2/(4*1064**2*q)
        assert 4*e*(gain+3*x-Q(1,2)-d-q)*(57-p)==(56-p)*(57-p)+6*m
        assert (cost,cv,cr)==(A*S,A*u,A*v)
        assert (pen-A*M)*(1+2*z*K)==B*(V+2*z*R)
        assert 4*e*(3*y-2*d*w-2*q*z)>=3*(56-p)
    print('rejected',wrong)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
