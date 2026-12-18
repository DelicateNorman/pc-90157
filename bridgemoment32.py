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

def test(m,M,s=0,L=F(0),U=F(16),p=0,P=F(4,5),w=F(0)):
    lo,hi=d(m),d(M)
    H=lo*(lo-y)
    H1=hi*(hi-y)
    mu=F(16,m)
    assert 800<=m<M<=1600 and 15<lo<hi<16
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
        t=lo+265*p/H1
        base=L*L*max(F(0),L-y)/H1
        # w>0 restricts T1 from above; w<0 increases the lower bound.
        if w>0:top=t+w
        if w<0:t-=w
    assert 0<a<=z<=1
    def coef(i):
        b=1-F(2*(i+1),i*(M-15+i))
        assert 0<b<1
        return b
    def G(l):
        u=c*min(l,root(l*P))
        if s:u=min(u,l*(1/(4*(lo-1))+(s-1)/(4*(y-1))))
        else:
            u=min(u,c*(l*mu+root(l*delta)))
            if w>0 and L>5:
                u=min(u,z*min(2,l/(4*(L-1)))+min(2,l/(4*(y-1)))*(top-base)/y)
        return up(u)
    def un(r,k):return r*(1-F(r-1,k))
    B=[0]*17
    for i in range(15,0,-1):
        v=coef(i)*B[i+1]+G(31-2*i)/i
        B[i]=up(min(z+v,(a+v+root((a+v)**2+4*z*(z-a)*un(16-i,M-1)))/2))
    cost=c*P
    if s:
        v=max(F(0),P-F(512,M))*c
        cost=min(cost,((root(v)+root(v+8*s*mu))/2)**2)
        q=cost/t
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
        # Also center after removing the first mode.
        if L>5:
            xi=2*(16-L)/15
            xi=min(xi,2*mu+root(delta*(xi/L-F(2,M))))
            ca=(31*(5-y)+hi-L)/H
            if w>0:ca=min(ca,(top-base)/y**2)
            q=min(q,up((xi*z+ca*P)/t))
            for j in range(2,33,2):
                th=F(j,64)
                rem=xi*z+(delta*ca/(4*th)-A*base)/(1-th)
                q=min(q,up(A/(1-th)+(rem/top if rem<0 and w>0 else max(0,rem)/t)))
    # q bounds E0/T1, not E0.
    for i in range(1,17):
        assert t>0 and q>=0
        q=min(up(q*B[i] if i==1 else q*B[i]/t),G(32-2*i))
        ub=min(U,hi) if i==1 else un(17-i,M)
        t=F((S*(t-min(z,a+z*(z-a)*ub/t)-q/i)/coef(i))//1,S)
        if t<=0:return t
    return t




bands=((800,840,103),(840,900,100),(900,1000,98),(1000,1100,97),
       (1100,1200,95),(1200,1400,94),(1400,1600,90))
widths=tuple(F(n,4) for n in (2,4,6,8,12,16,1,3,5))


def tree(m,M,box,depth=0):
    l,u,p,q=box
    if test(m,M,0,*box)>0:return (box,(0,),())
    if l>5 and u-l<=F(1,4) and q-p<=1:
        for h in widths:
            if test(m,M,0,*box,h)<=0:break
            if test(m,M,0,*box,-h)>0:return box,(h,-h),()
    assert depth<=20,(m,M,box)
    if l>5 and u-l>q-p:
        x=(l+u)/2
        kids=((l,x,p,q),(x,u,p,q))
    else:
        x=(p+q)/2
        kids=((l,u,p,x),(l,u,x,q))
    return box,(),tuple(tree(m,M,t,depth+1) for t in kids)


def audit(m,M,box,node):
    assert len(node)==3 and node[0]==box
    a,b,p,q=box
    assert a<b and p<q
    cases,children=node[1:]
    if not children:
        assert cases==(0,) or (len(cases)==2 and cases[0]>0 and cases[0]==-cases[1])
        values=[test(m,M,0,*box,w) for w in cases]
        assert min(values)>0
        return [(len(cases),int(S*min(values)))]
    assert not cases and len(children)==2
    e,f=children
    x,y1=e[0][1],e[0][3]
    assert (e[0],f[0]) in (((a,x,p,q),(x,b,p,q)),((a,b,p,y1),(a,b,y1,q)))
    return audit(m,M,e[0],e)+audit(m,M,f[0],f)


def certificate(rows=bands):
    assert rows[0][0]==800 and rows[-1][1]==1600
    assert all(a[1]==b[0] for a,b in zip(rows,rows[1:]))
    lows=[]
    highs=[]
    for m,M,pct in rows:
        P=F(pct,100)
        assert m<M and F(512,m)<P<32
        low=[int(S*test(m,M,s,P=P)) for s in range(2,184)]
        assert min(low)>0
        high=[]
        K=(F(0),F(14),F(31,2),d(M))
        for a,b in zip(K,K[1:]):
            box=(a,b,P-F(512,m),F(32))
            high+=audit(m,M,box,tree(m,M,box))
        print('band',m,M,pct,'low',min(low),'boxes',len(high),'splits',
              sum(k-1 for k,_ in high),'high',min(v for _,v in high))
        lows+=low
        highs+=high
    return len(lows),min(lows),len(highs),sum(k for k,_ in highs),min(v for _,v in highs)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(certificate())
