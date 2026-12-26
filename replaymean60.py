"""Polynomial verification of the averaged spectral bound."""
from fractions import Fraction as R
from replaydisk56 import Poly,control,certify
from replayproducts36 import odd
def certify_sum(a=410):
    X=Poly({(1,0):R(1)});Y=Poly({(0,1):R(1)})
    v=63+574*X;u=63+(v-63)*Y
    def d(x):return (x-11)*(x-11)
    def e(x):return 121+41*x
    # Coordinates are in hundredths. Multiply the scalar gap by 10^8.
    cost=a*10000+4400*(1274-u-v)+65*(637-u)*(637-v)
    assert a*10000+8800*574+65*574**2>=5800000
    den=330000-6600*v+279*v*v
    assert min(map(min,control(den)))>0
    diff=(cost*d(u)*d(v)-2900000*(d(u)*e(v)+d(v)*e(u)))*den
    diff-=10**8*(220000+6000*v)*(d(u)*d(v)-e(u)*e(v))
    V=62*X
    base=377+4*V-(a*V*V+88*115*V+65*115**2)*R(1,5000)
    return certify(control(diff)),certify(control(base)),certify(control(base-2*V*(35839-580*V)*R(1,10000)))
def check():
    for p,j,u,m in [(18,10,63,300),(20,12,69,370),(22,15,75,470)]:
        assert odd(p+1)*(10000*u+j*100*p*(p-1)-1770*j*j)<10000*m*m
        for a in range(4):
            assert 2*(57-p)*(a*(55-p+a)-(56-p))<=a*(a-1)*(56-p+a)*(55-p+a)
    print('Bernstein leaves',certify_sum())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
