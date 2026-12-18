"""Simultaneous tangent tests and active-pair estimates for (8,9,10)."""
import json
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb,prod
from pathlib import Path

if not __debug__:
    raise RuntimeError('enable assertions')

K=(8,9,10)
P=Q(2,5)
H=Q(1223,200)
xi=Q(27,10)
ETA=(578,542,512)
I=range(3)


def positive(M):
    for i in range(6):
        assert M[i][i]>0
        for j in range(i+1,6):
            y=M[j][i]/M[i][i]
            for k in range(i+1,6):M[j][k]-=y*M[i][k]


def node(L,R,data):
    assert len(data)==16 and all(type(v)==int for v in data)
    a,b,c,q,beta=data[:3],data[3:6],data[6:9],data[9:15],data[15]
    assert min(a)>0 and beta>=0 and R[3]-L[3]<=1
    def test(level,x):
        M=[[Q(0)]*6 for _ in range(6)]
        for i,k in enumerate(K):
            M[i][i]=M[i+3][i+3]=Q(2*a[i]*comb(27-k,level),comb(k,level))
            j,l=(i+1)%3,(i+2)%3
            M[j][l]=M[l][j]=Q(b[i])
            M[3+j][3+l]=M[3+l][3+j]=Q(-b[i])
            M[j][3+l]=M[3+l][j]=M[3+j][l]=M[l][3+j]=Q(c[i])
        if level==1:
            h=[(27-k)*v/18 for k,v in zip(K,x)]+[0]*3
            for i in range(6):
                for j in range(6):
                    M[i][j]+=q[i]*h[j]+h[i]*q[j]
        positive(M)
    test(2,None)
    for x in product(*zip(L[:3],R[:3])):test(1,x)
    for t in (L[3],R[3]):
        u,v=2*t/(1+t*t),(1-t*t)/(1+t*t)
        lin=[u*b[i]+v*c[i] for i in I]
        assert sum(max(z*m,z*n) for z,m,n in zip(lin,L,R))<0
        for w in product(range(3),repeat=3):
            x=[(L[i],(L[i]+R[i])/2,R[i])[w[i]] for i in I]
            y=[(L[i]**2,L[i]*R[i],R[i]**2)[w[i]] for i in I]
            z=sum(a[i]*(1-y[i])+lin[i]*x[i]-b[i]*x[i-1]*x[i-2] for i in I)
            assert z+beta*(sum(y)-P)<0


def boxes(tree):
    it=iter(tree)
    stats=[0,0]
    def visit(L,R):
        entry=next(it)
        if entry is None:
            assert sum(t*t for t in R[:3])<P
            stats[0]+=1
        elif type(entry)==int:
            assert 0<=entry<=3
            i=entry
            m=(L[i]+R[i])/2
            visit(L,R[:i]+[m]+R[i+1:])
            visit(L[:i]+[m]+L[i+1:],R)
        else:
            node(L,R,entry)
            stats[1]+=1
    visit([Q(0)]*3+[Q(-1)],[Q(x,1000) for x in ETA]+[Q(1)])
    assert next(it,it) is it
    return tuple(stats)

# Three slot constants, outside count, three joint comparisons,
# one individual comparison (half-degree 10). Divide by denominator.
ROWS=[
 (27,(133,144,153,0,27,0,0,0)),
 (884,(4284,4658,4964,238,1275,0,0,21)),
 (100000,(487945,527945,559945,16056,55164,69093,68578,13781)),
 (3876,(21641,23103,24548,-646,0,975,0,0)),
 (46,(256,274,292,-9,0,0,0,0)),
]
S=[Q(v,1000) for v in (12122,12086,11976,11655,11183)]


def flat(d,den,nums):
    n=27-d
    a,b,c,r,*z=[Q(v,den) for v in nums]
    assert min(z)>=0
    for i,k in enumerate(K):
        for w in range(2*d+1):
            t=k-Q(w,2)
            top=t*(n+1-t)/n
            upper=(a,b,c)[i]+r*w
            if w%2:
                assert top-Q(1,2)-Q(1,4*n)<=upper
                continue
            assert top-1<=upper
            gain=sum(z[:3]) if w in (0,2*d) else z[i] if w==2 else Q(0)
            if i==2 and w in (0,2,2*d):gain+=z[3]
            assert top<=upper+gain*Q(comb(n,k-w//2),comb(27,k))
    bound=(a+b+c+2*d*r+P*sum(z[:3])+z[3]*Q(ETA[-1],1000)**2)/3
    assert n*bound<S[d]**2
    return bound


def prefix():
    for d,row in enumerate(ROWS):flat(d,*row)
    x=H-Q(1,3)
    cap=Q(1217,2500)
    assert x*G(H)<cap**2
    # Numerator of the derivative of x G(x+1/3).
    tau=Q(9,10)
    assert 2*(tau+(Q(3,2)+3*tau)/3)*x>tau
    assert (tau+(Q(3,2)+3*tau)/3)*x*x>tau*x+Q(1,6)
    s=[cap*i for i in range(23)]+S[::-1]
    v=[b-a for a,b in zip(s,s[1:])]
    assert v==sorted(v,reverse=True) and min(v)>=0
    result=sum(t*t for t in v)+Q(1,3)
    assert result<H
    return result


Y={8:(75,64,55,389,262,184),9:(82,71,63,452,315,230),10:(88,78,70,513,367,277)}

def G(x):
    u=x-Q(1,3)
    tau=Q(9,10)
    return (Q(1,3)+tau*u)/(Q(1,3)+Q(3,2)*(u-Q(1,3))**2+3*tau*u*u)


def line(k,s):
    m=27
    e=(s-1)*G(xi)+G(H if s<20 else xi)
    def c(r):return 1-Q(2*r+2,r*(m+1-k+r))
    def upper(p):
        v=[Q(0)]*(p//2+2)
        for i in range(p//2,0,-1):
            v[i]=1+c(i)*v[i+1]+(p-2*i)*e/i
        return v
    a,b=upper(2*k)[4],Q(0)
    Z=upper(2*k-1)
    w=Y[k]
    for i in (3,2,1):
        y=Q((20-s)*w[i-1]+(s-2)*w[i+2],180)
        d=2*y-1-c(i)*a
        assert d>0
        a,b=y*y/d,(prod(Z[1:i+1])/i+c(i)*b)/d
    return a,b

def steps():
    ks=K
    for s in range(2,21):
        L=(s-1)*xi+(H if s<20 else xi)
        a,b=zip(*(line(k,s) for k in ks))
        yield L-(s+sum(a)+2*s*max(b))/3


@cache
def check():
    tree=json.loads(Path(__file__).with_name('tangent54.json').read_text())
    stats=boxes(tree)
    assert prefix()<H and min(steps())>0
    return stats


if __name__=='__main__':
    from verifycross import verify
    raw,cert=json.loads(Path(__file__).with_name('last54.json').read_text())
    print('direct and quadratic leaves:',*check())
    print('prefix:',prefix())
    print('linear margins x1000, floors:',[int(1000*g) for g in steps()])
    B,coeff,vals,_=verify(K,raw,cert,tangent=True)
    print('terms, cubics, weights, floor:',len(cert),len(coeff),len(vals),(-B)//10**39)
    print('B =',B)
