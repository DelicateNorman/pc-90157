"""Rational constants for the lifting estimates in dimension 60."""
from fractions import Fraction as Q
from math import comb as C

from data60 import table,rates,vals,params60

def purity(d):
    # Only odd self strings occur. Compute the transfer inverse.
    t={17:Q(85,6),19:Q(97,6),21:Q(85,6),27:Q(38)}[d]
    bound=0
    for j in range(1,d+1,2):
        b=[]
        for r in range(4):
            y=C(d-j,r)*C(d-j+r,r)
            b.append((-1)**r*(y-sum((-1)**i*C(d-i,r-i)*b[i]for i in range(r))))
        bound=max(bound,b[3]+t*(b[1]-Q(d*d,60)))
    return bound

def mode(p,k):
    # 4(y-.88) times the occupation numerator is no larger than the denominator.
    # Use a rational lower estimate on each rectangular box in y and t.
    tau=1-Q(2,31-p//2)
    todo=[(Q('1.13'),k,Q(0),Q(1),0)]
    count=depth=0
    while todo:
        lo,hi,u,v,d=todo.pop()
        assert d<30
        count+=1;depth=max(d,depth)
        r=min(v,max(u,Q(1,2)))
        if lo**2*(tau+(1-tau)*u)-(2*hi-1)*v**2>=4*(hi-Q('.88'))*(v+tau*hi)*r*(1-r):continue
        mid=(lo+hi)/2;b=(u+v)/2
        for x,y in ((lo,mid),(mid,hi)):
            for z,w in ((u,b),(b,v)):todo.append((x,y,z,w,d+1))
    return count,depth

def estimate(i):
    p,h,k,V,R,L,M,a,b,c,S,m,u,v,x,y,e,d,q0=vals(i)
    p=int(p)
    *_,hcost,fixed,var,cv,cr=params60(i)
    assert min(h,V,R,M,b,c,d,q0,m,e,y)>0
    assert 0<=u<=4*a*V-2*L and a*V<=L and 0<=v<=4*b*V+2*c*R
    dv,dr,charge=u,v,d
    s,tol=rates(i)
    assert 2*h<s<k and a*2*V>=L
    D=(s-2*h)*(p-1)
    assert (59*h*h+D*p/60)<=L*(1-tol) and D**2<=M*4*tol*(1-tol)
    def z(u):return u*(u-s)/(u-h)**2
    def G(v):return Q(1,4)/max(Q('.25'),v-Q('.88'))
    def upper(u,v):return a+b*(2*k-u-v)+c*(k-u)*(k-v)
    todo=[(s,k,s,k,0)]
    count=depth=0
    while todo:
        u,v,r,t,d=todo.pop()
        if u>t:continue
        assert d<30
        count+=1;depth=max(depth,d)
        v=min(v,t);r=max(u,r)
        if upper(v,t)>=G(r)*(1-(1-z(v))*(1-z(t)))+L*(2-z(u)-z(r))/(2*V):continue
        mid=(u+v)/2;cut=(r+t)/2
        for l,j in ((u,mid),(mid,v)):
            for w,i in ((r,cut),(cut,t)):todo.append((l,j,w,i,d+1))
    assert upper(s,s)>=L/V and 2*(a*V**2+2*b*V*R+c*R**2)<S
    q=V+2*h*C(p,2)-1770*h*h
    assert q*purity(p+1)<m*m
    l=56-p
    for j in range(4):
        assert (3-j)*(58-p-j)<=l+Q(2,l+1)*C(3-j,2)*C(59-p-j,2)
    assert l<=4*e*y
    assert Q(1,2)-3*x+charge+q0+(l+6*m/(l+1))/(4*e)<=hcost
    A=(3*y*(1-Q(p-2,56)))**2/(4*charge)
    B=(3*y*(1-Q((p-1)*(p-2),56*57)))**2*V/(4*q0)
    assert A*S<=fixed and A*M+B<=var and 0<=cv<=A*dv and 0<=cr<=A*dr
    return p,mode(p,k),(count,depth),purity(p+1),A*S,A*M+B

def check():return [estimate(i) for i in range(len(table))]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
