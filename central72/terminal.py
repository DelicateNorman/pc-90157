"""Fourth-order affine bounds and quartic comparison."""
from gmpy2 import mpq as Q
from itertools import product
from math import comb as C,isqrt
import json
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parent.parent))
from verifyfour66 import factors
assert __debug__
def up(q):
    assert q>=0
    return Q(isqrt(int(q*10**20))+1,10**10)
def G(t):return (Q(1,3)+13*t/14)/(Q(1,2)-t+30*t*t/7)
def prefix():
    a=[Q(k,10**6)for k in ([486281]*16+[449128]*15+[439223,411221,276985,156776,74439])]
    assert len(a)==36 and a==sorted(a,reverse=True) and a[0]**2>=Q(13,2)*G(Q(13,2))
    data=json.loads(Path('deep8/p8.json').read_text())
    assert len(data)==20
    for d,p in enumerate(data):
        b=sum(p[:3])+2*d*p[3]+Q(504,1000)*sum(p[4:10:2])+sum(Q(e,1000)**2*z for e,z in zip([502,502,501],p[5:10:2]))
        val=[b/(3*10**9),Q(24969,100),Q(24476,100),Q(23617,100),Q(22370,100)][d] if d<=4 else b/(3*10**9)
        assert sum(a[:36-d])**2>=val,(d,float(val),float(sum(a[:36-d])**2))
    b,c,d=[sum(w**k for w in a)for k in (2,4,6)]
    assert b<=Q('7.278107') and Q('1.577356')<=c<=Q('1.578') and d<=Q('.347163')
    print('prefix',float(b),float(c),float(d))
def maximum(A,B,C0,D,E):
    # Bound A + Bq + C0 q² + D q³ + E q⁴ on [0,3.1] by bracketing the stationary point.
    assert A>0 and B>0 and D<0 and E<0
    def value(q):return A+q*(B+q*(C0+q*(D+q*E)))
    def slope(q):return B+q*(2*C0+q*(3*D+4*q*E))
    # B>0 and E<0, D<0 give exactly one positive root by Descartes.
    l,r=Q(0),Q(31,10)
    assert slope(r)<0
    for i in range(16):
        m=(l+r)/2
        if slope(m)<0:r=m
        else:l=m
    assert slope(l)>=0 and slope(r)<0
    return A+B*r+max(C0*l*l,C0*r*r)+D*l**3+E*l**4
def cell(lo,hi,zlo,zhi):
    e=G(L);J=1-g0
    p=(18,18,36)
    pts=[([a,a,3*t-2*a],[z,z,2-2*z]) for a,t,z in product((lo,hi),(L,U),(zlo,zhi))]
    def mid(seq):return (min(seq)+max(seq))/2
    y2=3*L-2*hi
    assert Q(9153,2000)<y2<=Q(9153,1000)
    residual=om*up(y2*(Q(9153,1000)-y2))
    R=[]
    for i,w in enumerate(p):
        eta=mid([y[i]+z[i]/2 for y,z in pts])
        R.append([2*eta*(y[i]+z[i]/2)-eta**2-(1+2*g1)*y[i]-z[i]*(2*w*e+2-72*e)/4+w*e*(2-(72-w)*e)/4-(2 if i==2 else 1)*residual for y,z in pts])
    assert min(map(min,R))>0
    bounds=[Q(0)]*len(pts)
    for i,r,lam,weight in [(0,Q(258,1000),Q(33,100),20),(2,Q(73,1000),Q(22,100),26)]:
        s,t=[k for k in range(3)if k!=i]
        u,k,_,v,T,N,sig=map(Q,factors(p[s],p[t]))
        H=Q((p[i]//2+2)*(35-p[i]//2),36);h=up(H)
        assert 0<u<1 and 0<v<1 and k>0 and h<Q(31,10)
        X=[v*y[s]+(1-v)*y[t]for y,z in pts]
        D=[1+y[i]-z[i]for y,z in pts]
        d0,d1=min(D),max(D)
        c0,c1=(T-max(X))/(N-d0),(T-min(X))/(N-d1)
        assert 0<d0<d1<N and 0<c0<c1<min(X)/d1
        A=sig+(6-2*J)*k*c1;B=2*J*k;C0=A+B*min(X)/d1
        beta=mid(X)/mid(D)-T/N
        assert 0<beta<2*(min(X)/d1-T/N)
        f=4*k*k/lam;v0=4*d0/(N-d0)
        b0=2*J+f*((om*h)**2+C(p[i]+4,2)*e*e-v0*H*(1-om/2))
        b1=f*2*J*om*h;b2=f*(J*J+v0)
        slope=4*r*k*om*(max(X)/d0-c0)*h
        loss=maximum(r*r*H*b0,r*r*H*b1+slope,r*r*(H*b2-b0)-2*r*C0,-r*r*b1,-r*r*b2)
        for m,(x,d) in enumerate(zip(X,D)):
            bounds[m]+=weight*(2*r*(u*R[s][m]+(1-u)*R[t][m]-H*(A*d+B*x))-loss*d+lam*N/(N-d0)*(2*beta*(x-T*d/N)-beta**2*d))
    return min(bounds)
