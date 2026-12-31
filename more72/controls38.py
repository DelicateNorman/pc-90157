"""Check maximizers, induction, scalar cuts and detection of altered prices."""
import checks as ck
from checks import v,u,R,tables,comb
from itertools import permutations
from math import factorial
from copy import deepcopy
import checkcut72 as prior
prior.R=R
def expect_failure(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('altered input passed')

def trial(j):
    x=R(1,factorial(36))
    for t in j:x*=R(factorial(36-t),factorial(t))
    return x

def test(batch):
    rows=ck.prepare(batch)
    known=set(ck.groups[38]) if batch==42 else set()
    n=0
    for r,(meta,X,tree,lp,w,prices) in enumerate(rows,4):
        j=tables.triples[r]
        f=trial(j)
        for a,b,c in permutations(j):
            assert f==R(comb(a+b,a)*comb(36-b,a),comb(36,a))
        def earlier(t):
            a,b,c=sorted(t)
            return a<=4 or a+b<=17 or a+b==18 and a<9 or (a,b,c) in known
        assert not earlier(j)
        for i,k in enumerate(j):
            if k<=8:assert earlier([k,k,36-2*k])
            for q in (1,2,3):
                assert earlier([k,q,36-k-q])
                for dst in range(3):
                    if dst==i:continue
                    y=list(j)
                    y[i]-=q;y[dst]+=q
                    assert trial(y)/f==R(comb(k,q)*comb(36-k+q,q),comb(j[dst]+q,q)*comb(36-j[dst],q))
                    assert v.prefix_move(j,i,dst,q)==(earlier(y) or sorted(y)==list(j))
        print(j,'value',f,'paired',prior.trial(r),'moves',prior.moves([R(*a)for a in w],r),flush=True)
        known.add(j)
        for fn in (v.boxes,u.treecheck):
            n+=expect_failure(fn,[4],j,tables.eta72[r],R(tables.thresholds[r][0],1000))
        for fn in (v.branches,u.sector):
            for d in range(1,5):
                bad=deepcopy(lp[d])
                bad[0]=[9999,0]
                n+=expect_failure(fn,r,d,bad)
        for fn in (v.verify,u.verify):
            for j0,(den,indices,cost) in enumerate(prices):
                n+=expect_failure(fn,r,w,0,indices,cost,j0)
                n+=expect_failure(fn,r,w,den,indices[1:],cost,j0)
            den,indices,cost=prices[-1]
            bad=cost.copy()
            bad[6]+=1
            n+=expect_failure(fn,r,w,den,indices,bad,len(prices)-1)
        if tables.floors[r]:
            for k in range(len(tables.floors[r])):
                n+=expect_failure(ck.second.check_floor_sharp,r,k,3000)
    print('rejected',n)
if __name__=='__main__':
    import sys
    for batch in (list(map(int,sys.argv[1:])) or [38,42]):test(batch)
