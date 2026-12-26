"""Independent scope, transfer and case checks for the four triples."""
from fractions import Fraction as Q
from math import comb,factorial
from itertools import product,permutations
from data58 import triples,plans,vals,params58
from verifyall58 import permitted
from checkrange66 import reject
from replayrates58 import verify

def value(t):
    f=Q(1,factorial(29))
    for i in t:f*=Q(factorial(29-i),factorial(i))
    return f

def scope():
    allj=set()
    for n in range(2,29):
        for k in range(1,n):
            t=tuple(sorted((k,n-k,29-n)))
            assert value(t)==Q(comb(n,k)*comb(29-n+k,k),comb(29,k))
            allj.add(t)
    known={t for t in allj if sum(t[:2])<=16}
    middle={t for t in allj if sum(t[:2])==17}
    assert middle=={(i,17-i,12)for i in range(5,9)}
    print('through 32, at 34, remaining',len(known),len(middle),len(allj-known-middle))
    known.update(middle)
    for t in triples:
        assert t not in known and sum(t)==29
        r=t[0]
        if r<=8:assert tuple(sorted((r,r,29-2*r))) in known
        for i in t:
            for d in [2,3]:assert tuple(sorted((d,i,29-d-i))) in known
        counts=[]
        for q in [1,2,3]:
            count=0
            for s,h in permutations(range(3),2):
                a=list(t)
                ratio=Q(1)
                for _ in range(q):
                    ratio*=Q(a[s]*(30-a[s]),(a[h]+1)*(29-a[h]))
                    a[s]-=1
                    a[h]+=1
                u=tuple(sorted(a))
                assert ratio*value(t)==value(u)
                assert permitted(t,s,h,q)==(u in known or u==t)
                count+=permitted(t,s,h,q)
            counts.append(count)
        print(t,value(t),counts)
        known.add(t)
    assert known==allj and len(known)==70

def cover(index,branches):
    # Each Boolean stands for a violation of a variance or remainder cap.
    # A lifted row requires both corresponding flags to be false.
    keys=sorted({(row,t)for b in branches for _,row,_ in b for t in (0,1)})
    for flags in product([False,True],repeat=len(keys)):
        bad=dict(zip(keys,flags))
        def valid(i,row,t):
            assert 2*triples[index][i]==vals(row)[0]
            if t>=0:return bad[row,t]
            return not (bad[row,0] or bad[row,1])
        assert any(all(valid(*rec)for rec in b)for b in branches)
    return 2**len(keys)

def main():
    scope()
    wrong=0
    for i,b in enumerate(plans):
        print('case flags',i,cover(i,b))
        for k in range(len(b)):
            wrong+=reject(cover,i,b[:k]+b[k+1:])
    for i in range(6):
        wrong+=reject(verify,i,-2000)
        p,h,K,V,R,L,M,a,b,c,S,m,u,v,x,y,e,d,q=vals(i)
        _,_,_,_,_,_,_,gain,cost,pen,cv,cr=params58(i)
        # Eliminate the two free charges and verify the final inequality directly.
        A=Q((y*(56-p))**2,1296*d)
        B=Q((y*(2970-(p-1)*(p-2)))**2*V,4*990**2*q)
        assert 4*e*(gain+3*x-Q(1,2)-d-q)*(55-p)==(54-p)*(55-p)+6*m
        assert (cost,pen,cv,cr)==(A*S,A*M+B,A*u,A*v)
    print('rejected',wrong)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
