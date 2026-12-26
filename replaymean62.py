"""Bernstein subdivision and odd transfer checks for the mean estimates."""
from fractions import Fraction as R
from math import comb
from replaydisk56 import Poly,control,certify

def odd(n):
    shift={15:R(49,6),17:R(85,6),19:R(97,6),21:R(85,6),29:R(39)}[n]
    def val(j,r):
        return sum((-1)**k*comb(n-j,k)**2*comb(j,r-k)for k in range(r+1))
    return max(val(j,3)+shift*(val(j,1)-R(n*n,62))for j in range(1,n+1,2))

def certify_sum(a=390):
    X=Poly({(1,0):R(1)});Y=Poly({(0,1):R(1)})
    v=45+599*X;u=45+(v-45)*Y
    def d(x):return (x-11)*(x-11)
    def e(x):return 121+23*x
    # Coordinates in hundredths, scalar gap multiplied by 10^8.
    cost=a*10000+4200*(1288-u-v)+101*(644-u)*(644-v)
    assert a*10000+8400*599+101*599**2>=5400000
    def pair(tau):
        den=5000-100*v+(R(3,2)+3*tau)*v*v
        assert min(map(min,control(den)))>0
        diff=(cost*d(u)*d(v)-2700000*(d(u)*e(v)+d(v)*e(u)))*den
        diff-=10**8*(R(10000,3)+100*tau*v)*(d(u)*d(v)-e(u)*e(v))
        return certify(control(diff))
    V=52*X
    base=325-(a*V*V+84*55*V+101*55**2)*R(1,5000)
    return pair(R(23,25)),pair(R(11,12)),certify(control(base)),certify(control(base-2*V*(28081-540*V)*R(1,10000)))
def check():
    for p,u,m in [(14,36,141),(16,52,211),(18,64,276),(20,70,327),(28,150,799)]:
        assert odd(p+1)*u<m*m
        for a in range(4):
            assert 2*(59-p)*(a*(57-p+a)-(58-p))<=a*(a-1)*(58-p+a)*(57-p+a)
    print('Bernstein leaves',certify_sum())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
