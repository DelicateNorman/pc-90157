"""Supplementary controls for the paired phases and the outside tests."""
from math import comb as C, prod
from itertools import combinations, product
from fractions import Fraction as Q
import mixedrange66 as A, replaymixedrange66 as B
from rangeparams66 import polys,table
from checkprimitive80 import prodw,add,mass,power

def rejected(call,*args):
    try:call(*args)
    except AssertionError:return 1
    raise AssertionError("perturbation passed")

def projections():
    n=fail=0
    for row,lst in zip(table,polys,strict=True):
        a,b,c,x=[Q(s,1000) for s in row[5:9]]
        for i,g in enumerate(lst):
            R=[Q(k,10**15) for k in g]
            exact=A.calc(R)
            dual,w=B.expression(g)
            for j,f in enumerate(exact):
                assert {k:y for k,y in f.items() if y}=={k:v[j] for k,v in dual.items() if v[j]}
            for r in (1,2,3,6,15,19):
                # The symmetric group on each of two constant-coordinate sets
                # reduces slice projections to hypergeometric orthogonal polynomials.
                d=39*r*(39-r)
                v=[39*j-16*r for j in range(min(r,16)+1)]
                u=[Q(C(r,j)*C(39-r,16-j),C(39,16)) for j in range(len(v))]
                assert sum(u)==1
                def dot(f,h):return sum(a*b*z for a,b,z in zip(f,h,u))
                eta=int(i!=2)
                z=[sum(y*h**j/d**(j//2) for j,y in enumerate(R)) for h in v]
                V=[]
                expected=[dot(v,z)**2/(dot(v,v)*d**eta)]
                for k in range(3):
                    b0=[Q(h**k) for h in v]
                    for j in V:
                        L=dot(b0,j)/dot(j,j)
                        b0=[a-L*b for a,b in zip(b0,j)]
                    l=dot(b0,b0)
                    if l:V.append(b0)
                    expected.append(dot(b0,z)**2/(l*d**eta) if l else 0)
                expected.append(dot(z,z)/d**eta-sum(expected[1:]))
                pw=[r*(39-r)**j+(39-r)*(-r)**j for j in range(27)]
                for k,y in enumerate(expected):
                    val=sum(t*prod(pw[j] for j in h)/d**(sum(h)//2) for h,t in exact[k].items())
                    assert val==y and val>=0
                    n+=1
            bad=list(g)
            bad[eta]+=10**13
            t,h,l=[(a,0,0),(b,c,x),(b,c,-x)][i]
            e=Q(row[13+i],10**6)
            fail+=rejected(B.coupon,bad,e,t,h,l,eta)
            fail+=rejected(A.error,[Q(k,10**15) for k in bad],e,t,h,l,eta)
    print("mixed projected quantities and rejected changes",n,fail)

from checkmixed80 import disk,outside
if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    disk();outside();projections()
