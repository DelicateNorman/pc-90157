"""Rational constants for the lifting estimates in dimension 60."""
from replaytwelve28 import R as Q
from math import comb as C

from prices36 import table,vals,params60

def purity(d):
    # Only odd self strings occur. Compute the transfer inverse.
    t={15:Q(49,6),17:Q(85,6),19:Q(97,6),21:Q(85,6),23:Q(24),25:Q(33)}[d]
    bound=0
    for j in range(1,d+1,2):
        b=[]
        for r in range(4):
            y=C(d-j,r)*C(d-j+r,r)
            b.append((-1)**r*(y-sum((-1)**i*C(d-i,r-i)*b[i]for i in range(r))))
        bound=max(bound,b[3]+t*(b[1]-Q(d*d,60)))
    return bound

from functools import cache
@cache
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
    p,h,k,V,R,L,M,a,b,c,S,m,dv,dr,x,y,e,charge,q0,s,tol,w,z,D=map(Q,vals(i))
    p=int(p)
    *_,hcost,fixed,var,cv,cr=map(Q,params60(i))
    assert min(h,V,R,M,b,c,charge,q0,m,e,y)>0 and min(w,z,a,dv,dr,D)>=0
    assert 2*h<s<Q('1.13')<k and 0<tol<1
    B=(s-2*h)*(p-1)
    assert (59*h*h+B*p/60)<=L*(1-tol) and B**2<=M*4*tol*(1-tol)
    # Two endpoint tests in R and a univariate quadratic in V.
    for r in (0,R):
        for flag in [0,1]:
            def excess(v):
                return S+dv*(v-V)+dr*(r-R)-2*(a*v*v+2*b*v*r+c*r*r+flag*v*(L-D*v))
            assert min(excess(0),excess(V))>=0
            if flag*D>a:
                peak=(4*b*r+2*flag*L-dv)/(4*(flag*D-a))
                if 0<peak<V:assert excess(peak)>=0
    def rem(t):return 1-t*(t-s)/(t-h)**2 if t>s else Q(1)
    def upper(u,v):return a+b*(2*k-u-v)+c*(k-u)*(k-v)
    assert upper(s,s)>=D
    # Below s in the first argument, convexity reduces to 0 and s.
    todo=[(s,k,s,k,0),(Q(0),Q(0),s,k,0)]
    count=depth=0
    while todo:
        u,v,r,t,d=todo.pop()
        if u>t:continue
        assert d<30,(i,u,v,r,t)
        count+=1;depth=max(depth,d)
        v=min(v,t);r=max(u,r)
        weight=Q(1)/max(1,4*(r-Q('.88')))/(1+w*(u+r))
        if upper(v,t)>=max(weight*(1-i0*j0)+D*(i0+j0)/2
                           for i0 in [rem(u),rem(v)] for j0 in [rem(r),rem(t)]):continue
        mid=(u+v)/2;cut=(r+t)/2
        for lo,hi in ([(u,mid),(mid,v)] if u<v else [(u,v)]):
            for w0,i0 in ((r,cut),(cut,t)):todo.append((lo,hi,w0,i0,d+1))
    q=V+2*h*C(p,2)-1770*h*h
    assert q*purity(p+1)<m*m
    l=56-p
    for j in range(4):
        assert (3-j)*(58-p-j)<=l+Q(2,l+1)*C(3-j,2)*C(59-p-j,2)
    assert l/(4*e)+2*(w*charge+z*q0)/3<=y
    assert Q(1,2)-3*x+charge+q0+(l+6*m/(l+1))/(4*e)<=hcost
    A=(3*y*(1-Q(p-2,56)))**2/(4*charge)
    B=(3*y*(1-Q((p-1)*(p-2),56*57)))**2*(V+2*z*R)/(4*q0*(1+2*z*k))
    assert A*S<=fixed and A*M+B<=var and 0<=cv<=A*dv and 0<=cr<=A*dr
    return p,mode(p,k),(count,depth),purity(p+1),A*S,A*M+B

def check():return [estimate(i) for i in range(len(table))]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
