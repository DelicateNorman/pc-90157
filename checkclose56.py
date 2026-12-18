"""Supplementary tests for the two-column proof."""
from math import comb as C
from fractions import Fraction as R
from itertools import permutations
from pathlib import Path
import sympy as S
import gzip
import json
import replayclose56 as A
import verifyclose56 as V


def reject(fn,*args):
    try:fn(*args)
    except AssertionError:return 1
    raise AssertionError('a mutation survived')


def rank_signs(k,side):
    # Eliminate the odd w's, then solve for six even weights from mass and Q.
    def scaled(m):
        n=2*m
        b=2*(k if side==1 else m-5-k)
        rows=[]
        for s in range(0,11,2):
            T=[sum((-1)**i*C(10-s,i)*C(b-s,i)*C(s,h-i) for i in range(h+1))
               for h in range(11)]
            Q=[R(0)]*11
            for i in reversed(range(11)):
                Q[i]=R(T[i])-sum(C(h,i)**2*Q[h]/C(n-b-10+2*h,h-i) for h in range(i+1,11))
            rows.append([1]+[Q[h]*C(n-b-10+11+h,10-h) for h in range(1,10,2)])
        return S.Matrix(rows).det(method='bareiss')
    limit=25 if side==1 else 50
    seq=[scaled(651+i) for i in range(limit+2)]
    v=seq[0]
    assert v
    count=0
    while seq:
        assert seq[0]*v>=0
        count+=bool(seq[0])
        if len(seq)==1:assert not seq[0]
        seq=[y-x for x,y in zip(seq,seq[1:])]
    assert scaled(10**6)*v>0
    print(k,side,count,'nonzero rank differences')

def moves(m,k):
    j=(5,k,m-5-k)
    n=0
    for i,a,_ in permutations(range(3)):
        x,y,z=sorted(q+(a==v)-(i==v) for v,q in enumerate(j))
        inside=(x==4 and y<=9) or (x==5 and y in (5,6,7))
        use=i==0 or (i==1 and (a==2 or k==6)) or (i==2 and a==1 and k==6)
        assert inside==use
        if use:
            f=R(C(k+5,5)*C(m-k,5),C(m,5))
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
    for m in (651,652,1300,1301,10000,1000000):
        assert moves(m,k)==(5 if k==6 else 3)
        weights=[int(p(m)) for p in polys]
        # Check dynamic move enumeration against the number of blocks.
        X=list(A.alternate(m,k))
        assert [n for n,_ in X if n]==dims
        A.identity(k,m,weights)
        # Perturb a free equation, a projection, an off diagonal and a cubic move and the spectral row.
        for i in [0,6,6+dims.index(2),len(weights)-2,len(weights)-1]:
            w=weights[:]
            w[i]+=1
            bad+=reject(A.identity,k,m,w)
        bad+=reject(A.identity,k,m,weights+[0])
    return bad


def spectral():
    m,q,t,d,z=S.symbols('m q t d z')
    # Clear the occupation estimate before and after completing the square.
    h=lambda a:1/(4*(a-1))
    v=S.symbols('v')
    P=d**2-(2*d-1)*z**2
    assert not S.cancel(z*(1-z)*((1-v)*z+d-d*d*v/z-(d-z)**2*v/(1-z))
                        -((d+z)*z*(1-z)-P*v))
    assert not S.expand(P-4*(d-1)*(d+z)*z*(1-z)-((2*z-1)*d+z*(z-2))**2-z*z*(1-z*z))
    U=lambda i:(q+1-i)*(m-q+i)/m
    factor=1-2*(t+1)/(t*(m-q+t+1))
    assert not S.cancel(U(t)-1-factor*U(t+1)-2*(q-t)/(t*m))
    assert not S.cancel(1+U(2)-q*(m-q+1)/m-2*(q-1)/m)
    x=R(41,10)
    for q in [11,12]:
        B=sum(R(2*(q-t),t) for t in range(1,q+1))
        c=R(q*(652-q),651)
        assert 1-R(30,642)>R(19,20)
        assert (B/2-q+1)*R(19,20)>q-1
        def margin(s,y):
            return s*(s-1)*y-(s*B-2*(q-1))*(h(c)+(s-1)*h(y))
        a,b,w=[margin(i,x) for i in (2,3,4)]
        p2=(w+a-2*b)/2
        p1=b-a-p2
        assert min(a,p1,p2)>0
        print(q,'B',B,'c',c,'margin',a,p1,p2)
        if q==12:assert margin(2,R(4))<0
        for s in range(2,int(C(2*q,2)/x)+1):
            assert margin(s,x)==a+(s-2)*(p1+(s-2)*p2)
        for m in [651,652,10000,10**6]:
            cap=R(q*(m-q+1),m)
            p=R(C(q,2),C(m,2))
            g=R(q*(m-q),m-1)
            assert cap==p+g and cap+(C(2*m,2)-1)*p==C(2*q,2)
            # Recur directly without replacing any factors by uniform bounds.
            A2=B2=R(0)
            for t in reversed(range(2,q+1)):
                u=1-R(2*(t+1),t*(m-q+t+1))
                A2,B2=1+u*A2,R(2*(q-t),t)+u*B2
            assert A2+1<cap
            for s in range(2,int(C(2*q,2)/x)+1):
                op=B2+2*(q-1)*(1-R(1,s))
                assert 1+A2+op*(h(cap)+(s-1)*h(x))<cap+(s-1)*x
            # Two disjoint pairing condensates: two modes strictly above x.
            d1=R(5*(m//3-4),m//3)
            d2=R((q-5)*(m-m//3-q+6),m-m//3)
            assert d1>x and d2>x and d1+d2-x<cap


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    spectral()
    bad=0
    with gzip.open(Path(__file__).with_name('close56.json.gz'),'rt') as f:cert=json.load(f)
    for k,y in cert:
        for side in [1,2]:rank_signs(k,side)
        bad+=test(k,y)
    print('4 rank polynomials; 48 moves;',bad,'rejections')
