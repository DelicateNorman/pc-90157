"""Finite weighted spectrum for 32 fermions. Units of the last ratio: 10^-9."""
try:
    from gmpy2 import mpq as F
except ImportError:
    from fractions import Fraction as F
from math import isqrt
S=10**9
y=F(27,10)
def up(u):return F(-(-u*S//1),S)
def root(u):
    assert u>=0
    return F(1+isqrt(u*S*S//1),S)
def d(m):return 16-F(240,m)-F(330,m*m)

def test(m,M,s=0,L=F(0),U=F(16),p=0,P=F(4,5)):
    lo,hi=d(m),d(M)
    H=lo*(lo-y)
    H1=hi*(hi-y)
    mu=F(16,m)
    assert 1600<=m<M<=3600 and 15<lo<hi<16
    if s:
        assert 2<=s<=183
        # if the excess target at the actual cap is violated, the chord can use lo
        z=a=F(1)
        c=min(31/y,1/lo+(s-1)/y)
        t=lo+(s-1)*y
    else:
        assert 0<p<P<=32 and 0<=L<U<=hi and U>y
        delta=P
        P+=F(512,m)
        c=(31*(5-y)+hi-5)/H
        z=min(F(1),U*(U-y)/H)
        u=min(U,(hi+5)/2,hi+5-L)
        a=u*(u-y)/H
        t=lo+300*p/H1
    assert 0<a<=z<=1
    def coef(i):
        b=1-F(2*(i+1),i*(M-15+i))
        assert 0<b<1
        return b
    def G(l):
        u=c*min(l,root(l*P))
        if s:u=min(u,l*(1/(4*(lo-1))+(s-1)/(4*(y-1))))
        else:u=min(u,c*(l*mu+root(l*delta)))
        return up(u)
    B=[0]*17
    for i in range(15,0,-1):
        v=coef(i)*B[i+1]+G(31-2*i)/i
        B[i]=up(min(z+v,(a+v+root((a+v)**2+4*(z-a)*(16-i)))/2))
    cost=c*P
    if s:q=cost/t
    else:
        if L>5:cost=min(cost,((31*(5-y)+hi-L)*P+2*U*(U-5)*(16-L)/15)/H)
        q=up(cost/t)
        A=2*mu/y
        B0=A*L*max(0,L-y)**2/H1
        for _ in range(14):
            v=delta*c*q
            h=A-B0/t+root(v/t) if v*t>=4*B0**2 else A+v/(4*B0)
            q1=up(h)
            if q1>=q:break
            q=q1
    # q bounds E0/T1, not E0.
    for i in range(1,17):
        assert t>0 and q>=0
        q=min(up(q*B[i] if i==1 else q*B[i]/t),G(32-2*i))
        t=F((S*(t-min(z,a+(z-a)*(17-i)/t)-q/i)/coef(i))//1,S)
        if t<=0:return t
    return t


def tree(m,M,box,depth=0):
    a,b,p,q=box
    if test(m,M,0,*box)>0:return box,()
    assert depth<17
    if b-a>q-p and b-a>F(1,1000) and a>5:
        x=(a+b)/2
        kids=((a,x,p,q),(x,b,p,q))
    else:
        x=(p+q)/2
        kids=((a,b,p,x),(a,b,x,q))
    return box,tuple(tree(m,M,t,depth+1) for t in kids)


def audit(m,M,box,node):
    assert node[0]==box and len(node)==2
    a,b,p,q=box
    assert a<b and p<q
    children=node[1]
    if not children:
        v=test(m,M,0,*box)
        assert v>0
        return [int(S*v)]
    assert len(children)==2
    e,f=children
    x,y1=e[0][1],e[0][3]
    assert (e[0],f[0]) in (((a,x,p,q),(x,b,p,q)),((a,b,p,y1),(a,b,y1,q)))
    return audit(m,M,e[0],e)+audit(m,M,f[0],f)


def certificate(marks=(1600,1720,1880,2100,2400,2800,3200,3600)):
    assert marks[0]==1600 and marks[-1]==3600
    lows=[]
    highs=[]
    for m,M in zip(marks,marks[1:]):
        assert m<M
        low=[int(S*test(m,M,s)) for s in range(2,184)]
        assert min(low)>0
        high=[]
        K=(F(0),F(14),F(31,2),d(M))
        for a,b in zip(K,K[1:]):
            box=(a,b,F(4,5)-F(512,m),F(32))
            high+=audit(m,M,box,tree(m,M,box))
        print('m',m,M,'low',len(low),min(low),'high',len(high),min(high))
        lows+=low
        highs+=high
    return len(lows),min(lows),len(highs),min(highs)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(certificate())
