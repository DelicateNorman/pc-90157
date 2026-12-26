"""Bernstein subdivision and odd transfer checks for the mean estimates."""
from fractions import Fraction as R
from math import comb
from replaydisk56 import Poly,control,certify

def odd(n):
    shift={11:R(5),13:R(4),15:R(49,6),17:R(85,6),19:R(97,6),21:R(85,6),23:R(24),25:R(33),27:R(38),29:R(39),31:R(239,6),33:R(335,6)}[n]
    def val(j,r):
        return sum((-1)**k*comb(n-j,k)**2*comb(j,r-k)for k in range(r+1))
    return max(val(j,3)+shift*(val(j,1)-R(n*n,66))for j in range(1,n+1,2))

from tables66 import triples,thresholds,params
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

def certify_sum(i,stage=0,subtract=0,table=params):
    k,limits,mix,(S,u,v),_,scalar=table[i][stage]
    S-=subtract
    j=triples[i]
    assert sum(t*(34-t) for t in j)*1000<(10*k+thresholds[i][1])*99
    low=high=R(32-j[0],34-j[0])
    s,a,b,c,D=scalar
    L=78650+R(1000*(2*j[2]-1)*(s-22),3)
    assert min(a,b,c,D)>0 and s>=34 and s<k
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
    for i in range(len(triples)):
      for stage in range(len(params[i])):
        _,limits,mix,_,_,_=params[i][stage]
        for k,u,m in zip(triples[i],limits[:3],mix,strict=True):
            p=2*k
            assert odd(p+1)*u<m*m
            for a in range(4):
                assert 2*(63-p)*(a*(61-p+a)-(62-p))<=a*(a-1)*(62-p+a)*(61-p+a)
        print('Bernstein leaves and slack',i,stage,certify_sum(i,stage))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
