"""Independent checks of coverage, prices and conditional hypotheses."""
from fractions import Fraction as Q
from math import comb,factorial
from itertools import permutations
from data60 import triples,plans,vals,params60,schedule,stages,table
from verifyfull60 import permitted
from checkrange66 import reject
from replayrates60 import verify

def value(t):
    f=Q(1,factorial(30))
    for i in t:f*=Q(factorial(30-i),factorial(i))
    return f

def scope():
    allj=set()
    for k in range(1,17):
        t=tuple(sorted((k,17-k,13)))
        assert value(t)==Q(comb(17,k)*comb(13+k,k),comb(30,k))
        allj.add(t)
    def earlier(t):
        return sum(t[:2])<=16 or t==(4,13,13)
    assert allj==set(triples)|{t for t in allj if earlier(t)}
    known=set()
    for t in triples:
        assert t not in known and not earlier(t)
        assert earlier(tuple(sorted((t[0],t[0],30-2*t[0]))))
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

def chain(index,branches,steps):
    # A surviving maximum has violated none of the previously excluded bounds.
    # Threshold equality is included in the exclusion, so strict upper bounds suffice.
    proven=set()
    closed=False
    for branch,step in zip(branches,steps,strict=True):
        assert not closed
        if index==3:
            delta=stages[step][2]
            assert delta is None or (2,delta,2) in proven
        tests=[]
        for i,t,z in branch:
            if z==2:
                assert i==2 and t>0
            else:
                assert 2*triples[index][i]==vals(t)[0]
            if z==-1:
                assert (i,t,0) in proven and (i,t,1) in proven
            else:
                assert z in (0,1,2)
                tests.append((i,t,z))
        assert len(tests)<=1
        if tests:proven.add(tests[0])
        else:closed=True
    assert closed

def main():
    scope()
    wrong=0
    for i,b in enumerate(plans):
        steps=schedule if i==3 else [0]*len(b)
        chain(i,b,steps)
        for k in range(len(b)):
            wrong+=reject(chain,i,b[:k]+b[k+1:],steps[:k]+steps[k+1:])
    wrong+=reject(chain,3,plans[3],[1]+schedule[1:])
    for i in range(len(table)):
        wrong+=reject(verify,i,-2000)
        p,h,K,V,R,L,M,a,b,c,S,m,u,v,x,y,e,d,q=vals(i)
        _,_,_,_,_,_,_,gain,cost,pen,cv,cr=params60(i)
        A=9*(y*(58-p))**2/(4*56**2*d)
        B=(y*(3192-(p-1)*(p-2)))**2*V/(4*1064**2*q)
        assert 4*e*(gain+3*x-Q(1,2)-d-q)*(57-p)==(56-p)*(57-p)+6*m
        assert (cost,pen,cv,cr)==(A*S,A*M+B,A*u,A*v)
    print('rejected',wrong)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
