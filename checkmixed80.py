"""Supplementary controls for the paired phases and the outside tests."""
from math import comb as C, prod
from itertools import combinations, product
from fractions import Fraction as Q
import mixed80 as A, replaymixed80 as B
from phasecoeff80 import polys,table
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
            for r in (1,2,3,6,15,20):
                # The symmetric group on each of two constant-coordinate sets
                # reduces slice projections to hypergeometric orthogonal polynomials.
                d=40*r*(40-r)
                v=[40*j-16*r for j in range(min(r,16)+1)]
                u=[Q(C(r,j)*C(40-r,16-j),C(40,16)) for j in range(len(v))]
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
                pw=[r*(40-r)**j+(40-r)*(-r)**j for j in range(27)]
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

def outside():
    tested=aligned=0
    for b in (4,6):
        for d in ([0]*b,[1]+[0]*(b-1),[1]*b,list(range(b)),[3,1,1]+[0]*(b-3)):
            g={3<<(2*i):v for i,v in enumerate(d) if v}
            Y=sum(t*t for t in d);R=sum(d)**2
            E=power(b,2)
            u=prodw(g,g)
            assert sum(u.get(k,0) for k in E)==R-Y
            assert mass(u)*R<=2*Y*Y*(R-Y)
            for k in range(1,b-1):
                for w in range(4):
                    f={}
                    for h in combinations(range(2*b),2*k):
                        I=sum(1<<i for i in h)
                        if w==0:value=1
                        if w==1:value=I%5-2
                        if w==2:value=int(all(((I>>(i*2))&3) in [0,3] for i in range(b)))
                        if w==3:value=I%7-3+1j*(I%3-1)
                        if value:f[I]=value
                    m=min(k,b-k-1)
                    a=mass(prodw(g,f))
                    assert 4*(m+1)*a<=(4*(m+1)*Y+m*R)*mass(f)
                    assert b*a<=(b-k)*(k+1)*Y*mass(f)
                    if w==2 and min(d)==max(d) and Y:
                        assert b*a==(b-k)*(k+1)*Y*mass(f)
                        aligned+=1
                    tested+=1
    print("outside products, sharp equalities",tested,aligned)

def disk():
    # Products of disk automorphisms give a bounded analytic polynomial jet.
    n=tight=0
    for a,b in product([Q(-3,4),Q(-1,3),Q(0),Q(1,2),Q(4,5),Q(1)],repeat=2):
        p=a*b
        s=a*(1-b*b)+b*(1-a*a)
        y=(1-a*a)*(1-b*b)-a*b*(2-a*a-b*b)
        if p<0:p,s,y=-p,-s,-y
        if p==1:assert s==y==0
        else:
            limit=1-p*p-s*s/(1-p)
            assert y<=limit and abs(s)<=1-p*p
            tight+=int(y==limit)
        n+=1
    assert tight>0
    print("disk jets, including equality",n,tight)
if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    disk();outside();projections()
