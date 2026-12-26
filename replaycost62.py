"""Bernstein subdivision and odd transfer checks for the mean estimates."""
from fractions import Fraction as R
from math import comb
from replaydisk56 import Poly,control,certify

def odd(n):
    shift={13:R(4),15:R(49,6),17:R(85,6),19:R(97,6),21:R(85,6),23:R(24),25:R(33),27:R(38)}[n]
    def val(j,r):
        return sum((-1)**k*comb(n-j,k)**2*comb(j,r-k)for k in range(r+1))
    return max(val(j,3)+shift*(val(j,1)-R(n*n,62))for j in range(1,n+1,2))

from data62 import triples,thresholds,params
X=Poly({(1,0):R(1)});Y=Poly({(0,1):R(1)})
def pair(K,tau,s,a,b,c,D):
 t=s+X*(K-s)
 u=s+Y*(t-s)
 def r(z):return R(121,10000)+(s-R('.22'))*z
 def T(z):return (z-R('.11'))*(z-R('.11'))
 B=a+b*(2*K-t-u)+c*(K-t)*(K-u)
 L=B*T(t)*T(u)-(r(t)*T(u)+r(u)*T(t))*(D/2)
 top=R(1,3)+tau*t
 den=R(1,2)-t+(R(3,2)+3*tau)*t*t
 assert min(map(min,control(den)))>0
 return certify(control(L*den-top*(T(t)*T(u)-r(u)*r(t))))

def certify_sum(i,subtract=0):
    k,limits,mix,(S,u,v),_=params[i]
    S-=subtract
    j=triples[i]
    assert sum(t*(32-t) for t in j)*1000<(10*k+thresholds[i][1])*93
    low,high=R(10,11),R(12,13)
    assert low<=1-R(2,32-j[0])<=high
    if i<9:
        assert max(j)<=14
        pars=(45,4000,430,1020,5400,280810)
    else:
        high=low
        assert j==(10,10,11)
        pars=(65,3870,353,567,4997,374810)
    s,a,b,c,D,L=pars
    assert L==73810+1000*(7 if i==9 else 9)*(s-22)
    args=[R(s,100)]+[R(z,100000)for z in (a,b,c,D)]
    tests=[pair(R(k,100),tau,*args)for tau in sorted({low,high})]
    V,W=limits[3:]
    diff=[]
    for t in range(8):
        x=(X+t)*R(V,8)
        y=Y*W
        target=S*100000+100*(u*(x-V)+v*(y-W))-2*(a*x*x+2*b*x*y+c*y*y)
        for z in (target,target-2*x*(L-D*x)):
            diff.append(min(map(min,control(z))))
    assert min(diff)>0,(i,min(diff))
    return tests,min(diff)/100000

def check():
    for i in range(1,10):
        _,limits,mix,_,_=params[i]
        for k,u,m in zip(triples[i],limits[:3],mix,strict=True):
            p=2*k
            assert odd(p+1)*u<m*m
            for a in range(4):
                assert 2*(59-p)*(a*(57-p+a)-(58-p))<=a*(a-1)*(58-p+a)*(57-p+a)
        print('Bernstein leaves and slack',i,certify_sum(i))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
