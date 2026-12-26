"""Independent Bernstein checks for two-mode products, exact rational arithmetic."""
from math import comb,prod
from fractions import Fraction as R
class Poly(dict):
    def __add__(self,y):
        if not isinstance(y,dict):y={(0,0):y}
        z=Poly(self)
        for k,v in y.items():z[k]=z.get(k,0)+v
        return z
    __radd__=__add__
    def __mul__(self,y):
        if not isinstance(y,dict):y={(0,0):y}
        z=Poly()
        for (i,j),v in self.items():
            for (p,q),w in y.items():
                k=(i+p,j+q)
                z[k]=z.get(k,0)+v*w
        return z
    __rmul__=__mul__
    def __sub__(self,y):return self+y*(-1)
    def __rsub__(self,y):return self*(-1)+y

def control(poly):
    n,m=map(max,zip(*poly))
    return [[sum(z*R(comb(a,i)*comb(b,j),comb(n,i)*comb(m,j))
                 for (i,j),z in poly.items() if i<=a and j<=b) for b in range(m+1)] for a in range(n+1)]

def split(L):
    l=[];r=[]
    while L:
        l.append(L[0]);r.append(L[-1])
        L=[(x+y)*R(1,2) for x,y in zip(L,L[1:])]
    return l,r[::-1]

def certify(C,h=0):
    if min(map(min,C))>0:return 1
    assert h<24
    return sum(certify(list(zip(*part)),h+1) for part in zip(*(split(row) for row in C)))

def pair(A=528,B=60,C=90):
    # v ranges from .75 to 6.07. At fixed v, u ranges from .75 to v.
    x=Poly({(1,0):R(1)})
    y=Poly({(0,1):R(1)})
    v=R(3,4)+R(133,25)*x
    u=R(3,4)+R(133,25)*x*y
    r=R(607,100)-u;t=R(607,100)-v
    upper=A+B*(r+t)+C*r*t
    den=38*v*v-20*v+10
    assert min(map(min,control(den)))>0
    def low(q):return 32*q+1
    def full(q):return (8*q-1)*(8*q-1)
    diff=upper*den*full(u)*full(v)
    diff-=10000*(5+9*v)*(full(u)*full(v)-low(u)*low(v))
    diff-=R(369000,968)*den*(low(u)*full(v)+low(v)*full(u))
    return certify(control(diff))
def signs():
    u=Poly({(1,0):1});t=Poly({(0,1):1})
    v=R(3,4)+R(133,25)*u
    # -G' and x' after multiplying by positive denominators
    assert min(map(min,control(342*v*v+380*v-190)))>0
    assert min(map(min,control(256*v+48)))>0
    # f(v,p) increases up to p=1/2 in the occupation variable.
    p=R(1,2)*t
    num=(p+R(9,10)*v)*p*(1-p)
    den=(R(9,10)+R(1,10)*p)*v*v-(2*v-1)*p*p
    dn=(p+R(9,10)*v)*(1-2*p)+p*(1-p)
    dd=R(1,10)*v*v-2*(2*v-1)*p
    return certify(control(den)),certify(control(dn*den-num*dd))
def check():
    # Alternative scalar checks
    t=Poly({(1,0):1})
    b=R(4,19)-R(13,19)*t
    c=R(20,323)*(1-t)+R(5,19)*t
    test=R(1521,10000)*(1-b)*(1-c)-c*(1+b)
    assert R(1521,10000)*3>R(8479,10000)*R(5,19)
    assert 2*(528*484**2+120*484*865+90*865**2)<483000000
    assert R(85**2,100)*R(1600,39)<3000
    r=R(441*9,1000*13)**2*R(25,54)
    assert r*483<21 and r*750+R(441,1000)**2*R(621,689)**2*R(605,2)<81
    return pair(),signs(),certify(control(test))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
