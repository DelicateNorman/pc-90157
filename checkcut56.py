"""Boundary, high precision and certificate rejection checks for 22 fermions."""
from itertools import combinations, permutations
from math import prod, comb as C
from fractions import Fraction as R
from pathlib import Path
from decimal import Decimal as D, localcontext
import gzip
import json
import verifycut56 as V
import replaycut56 as A


def gaps(k,l,u,w):
    m=k+l+5
    sigma,*values=[D(v)/10**9 for v in u]
    ks=(5,k,l)
    odds=[D(i)/(m-i) for i in ks]
    g=[D(C(i,2))/C(m-i,2) for i in ks]
    yield sigma-(1+(1-8*prod(odds)).sqrt())/2
    a=sum(g[i]*g[i-1] for i in range(3))
    b=2*prod(g)
    x=1+a+b
    for _ in range(40):
        x-=(x**3-a*x-b)/(3*x*x-a)
    assert abs(x**3-a*x-b)<D('1e-63')
    yield sigma-x
    for i,q in enumerate(ks):
        eta=values[i]
        rho=(odds[i-1]*odds[i-2]).sqrt()
        yield eta+2*((eta-rho)/(1-rho)).sqrt()-3*sigma/(2-sigma)
        for j,Q in ((i,q),(i+3,m-q)):
            n=m-Q
            d=D(w[j][0])/w[j][1]
            L=(((Q+1)*n-m*(1-eta**2))/d).sqrt()
            assert 1<d<D((Q+1)*n)/m
            # Maximize both parabolas, including endpoints (no branch flags).
            x=min((Q*(1-d/(Q+1))).sqrt(),L*Q/(2*(Q+1)))
            y=min((n*(n-d)/(n-1)).sqrt(),L/2)
            yield d-min(1+L*x-(1+1/D(Q))*x*x,L*y-y*y+(n-d)/(n-1))


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('accepted a corruption')


def perturb(record):
    _,m,e,v,w,d,piv,Y=record
    n=0
    for i in range(4):
        bad=v[:]
        bad[i]=1
        n+=reject(V.parameters,6,m-11,bad,w)
        n+=reject(A.validate,m,bad,w)
    for i in range(6):
        bad=w[:]
        bad[i]=[100001,100000]
        n+=reject(V.parameters,6,m-11,v,bad)
        n+=reject(A.validate,m,v,bad)
    return n


def exterior():
    def norm(a):return int(sum((v.conjugate()*v).real for v in a.values()))
    def project(a,i):return {k:v for k,v in a.items() if i not in k}
    def product(a,b):
        out={}
        for s,x in a.items():
            for t,y in b.items():
                if s&t:continue
                sign=(-1)**sum(i>j for i in s for j in t)
                out[s|t]=out.get(s|t,0)+sign*x*y
        return out
    for n in (23,24,25,26):
        X={frozenset((i+j)%n for i in (0,1,3,4,8,9,11,12,20,21)):1j**j for j in range(n)}
        Y={frozenset((i+j)%n for i in (2,5,6,7,10,13,14,15,16,17,18,19)):j-2j for j in range(5)}
        Z=product(X,Y)
        assert norm(Z)>0
        lhs=rhs=0
        for i in range(n):
            a,b=project(X,i),project(Y,i)
            assert n*norm(a)==(n-10)*norm(X)
            assert product(a,b)==project(Z,i)
            lhs+=norm(product(a,b))
            rhs+=norm(a)*norm(b)
        assert lhs==(n-22)*norm(Z)
        assert n*rhs==(n-10)*(n-12)*norm(X)*norm(Y)
    for m in (11,12,13):
        def pair(k):
            return {frozenset(2*i+t for i in S for t in range(2)):1j**sum(S)
                    for S in combinations(range(m),k)}
        X,Y=pair(5),pair(6)
        Z=product(X,Y)
        assert Z=={k:462*v for k,v in pair(11).items()}
        assert R(norm(Z),norm(X)*norm(Y))==R(462*C(m-6,5),C(m,5))

def moves(m,k,levels):
    j=[5,k,m-k-5]
    cnt=0
    f=R(C(5+k,5)*C(m-k,5),C(m,5))*(100000+levels[k])
    for i,a,_ in permutations(range(3)):
        x,y,z=sorted(t+(u==a)-(u==i) for u,t in enumerate(j))
        if x==4 and 6<=y<=9 or (x,y)==(5,5):
            level=0
        elif x==5 and y in levels:level=levels[y]
        else:
            assert i==2 and (a==0 or k==max(levels)) or i==1 and a==0 and k>6
            continue
        r=R(C(x+y,x)*C(x+z,x),C(m,x))*(100000+level)/f
        assert r==R(j[i]*(m-j[i]+1)*(100000+level),(j[a]+1)*(m-j[a])*(100000+levels[k]))
        if (i,a,k)==(1,0,6):assert r==1
        cnt+=1
    return cnt

def stress(r,k,L):
    h,m,e,v,w,d,p,Y=r
    n=0
    tests=[r[:-1]+[Y[:-1]],r[:-2]+[p[::-1],Y],r[:5]+[d+1,p,Y]]
    for i in (0,3,5,6,7,39,len(Y)-1):
        z=Y[:]
        z[i]+=1
        tests.append(r[:-1]+[z])
    for test in tests:
        n+=reject(V.check,test,k,L)
        n+=reject(A.replay,test,k,L)
    if e:
        for i in L:
            if abs(i-k)==1:
                bad=L.copy()
                bad[i]+=1
                n+=reject(V.check,r,k,bad)
                n+=reject(A.replay,r,k,bad)
    else:
        caps=V.parameters(6,m-11,v,w)[0]
        rows,sizes=V.system(k,m,h,L,caps)
        for a in [5,6,5+sizes.index(2),len(Y)-1]:
            z=V.decode(r,k)
            z[a]=-z[a]
            n+=reject(V.pd,z,sizes)
    return n


def main():
    exterior()
    count=bad=total=0
    points=[]
    least=1
    with gzip.open(Path(__file__).with_name('cut56.jsonl.gz'),'rt') as f:
        for line in f:
            family=json.loads(line)
            L=V.family(family)
            m=family[0]
            points.append((m,L[6]))
            for k,r in enumerate(family[1:],6):
                count+=moves(m,k,L)
                if m in (28,350,650,747,10000):bad+=stress(r,k,L)
                if not L[6]:
                    bad+=perturb(r)
                    with localcontext() as ctx:
                        ctx.prec=80
                        for t in gaps(6,m-11,*r[3:5]):
                            assert t>0
                            total+=1
                            least=min(least,t)
            if m>650:bad+=reject(V.family,family[:-1])
    assert len(points)==632
    for i in (0,197,*range(622,632)):
        for fn in V.coverage,A.cover:
            bad+=reject(fn,points[:i]+points[i+1:])
    for i in range(623,631):
        m,e=points[i]
        for fn in V.coverage,A.cover:
            bad+=reject(fn,points[:i]+[(m+1,e)]+points[i+1:])
    for fn in V.coverage,A.cover:
        bad+=reject(fn,points[:-1]+[(10000,320)])
    print(len(points),'dimensions;',count,'moves;',total,'decimal tests; minimum',least)
    print(bad,'rejections; projection dimensions 23..26; paired 11..13')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    main()
