"""Supplementary tests for the strip certificates."""
from math import comb as C
from fractions import Fraction as R
from itertools import permutations
from pathlib import Path
import gzip
import json
import replaywide8 as W
import replaystrip67 as A
import verifystrip67 as V


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('a mutation survived')


def wide():
    table=json.loads(Path(__file__).with_name('wide8.json').read_text())
    count=bad=0
    for k,base in ((8,338),(9,100)):
        for l in range(base,base+171):W.at(table,k,l)
        for pair in table:
            for poly in pair:
                d=max(j for i,j,a in poly)
                u=[W.value(poly,k,l) for l in range(base,base+d+1)]
                while u:
                    assert u[0]<0
                    count+=1
                    u=[y-x for x,y in zip(u,u[1:])]
                poly.append([0,0,1])
                bad+=reject(W.at,table,k,base)
                poly.pop()
        nums=[W.value(v,k,base-1) for a in table for v in a]
        assert max(nums)>=0  # cannot extend this sign test by one
    print('wide8',count,'differences, 342 identities')
    return bad

def ranks(m,k):
    # Set odd weights to zero. Even weights must be determined by Q_odd
    # and total mass. Compute rank in 5 variables, without symbolic pivots.
    n=2*m
    for b in [2*k,2*(m-4-k)]:
        rows=[]
        for s in (0,2,4,6,8):
            T=[sum((-1)**i*C(8-s,i)*C(b-s,i)*C(s,h-i) for i in range(h+1))
               for h in range(9)]
            Q=[R(0)]*9
            for i in reversed(range(9)):
                Q[i]=R(T[i])-sum(C(h,i)**2*Q[h]/C(n-b-8+2*h,h-i) for h in range(i+1,9))
            rows.append([1,*Q[1::2]])
        vals=[[R(x) for x in row] for row in rows]
        ans=R(0)
        for p in permutations(range(5)):
            a=R(1)
            for i,v in enumerate(p):
                a*=vals[i][v]*(-1)**sum(j>v for j in p[:i])
            ans+=a
        assert ans


def moves(m,k):
    j=(4,k,m-4-k)
    n=0
    for i,a,_ in permutations(range(3)):
        x,y,z=sorted(q+(a==v)-(i==v) for v,q in enumerate(j))
        inside=x<=3 or (x,y)==(5,5) or (x==4 and (y<=7 or y==8 and z>=338))
        use=i==0 or (i==1 and (a==2 or k==6)) or (i==2 and a==1)
        assert inside==use
        if use:
            f=R(C(k+4,4)*C(m-k,4),C(m,4))
            b=R(C(m-y,x)*C(m-z,x),C(m,x))
            assert b/f==R(j[i]*(m-j[i]+1),(j[a]+1)*(m-j[a]))
            n+=1
    return n

def test(k,raw):
    bad=0
    polys=[V.P(p) for p in raw]
    _,dims=V.system(k)
    # Sign failures independent of the identity test, including PSD with zero diagonal.
    for i in (5,6,5+dims.index(2),len(polys)-1):
        t=polys[:]
        t[i]=-t[i]
        bad+=reject(V.signs,t,dims)
    for strict in [True,False]:
        bad+=reject(V.psd,[[0,1],[1,3]],strict)
        bad+=reject(A.check_block,[3,1,0],2,strict)
    for m in (350,351,750,751,10000,1000000):
        ranks(m,k)
        assert moves(m,k)==(5 if k==6 else 4)
        weights=[int(p(m)) for p in polys]
        # Check dynamic move enumeration against the number of blocks.
        X=list(A.alternate(m,k))
        assert [n for n,_ in X if n]==dims
        A.identity(k,m,weights)
        # Perturb a free equation, a projection, an off diagonal and a cubic move.
        for i in [0,6,6+dims.index(2),len(weights)-1]:
            w=weights[:]
            w[i]+=1
            bad+=reject(A.identity,k,m,w)
        bad+=reject(A.identity,k,m,weights+[0])
    return bad


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    bad=wide()
    with gzip.open(Path(__file__).with_name('strip67.json.gz'),'rt') as f:cert=json.load(f)
    for k,y in cert:bad+=test(k,y)
    print('24 rank tests; 54 moves;',bad,'rejections')
