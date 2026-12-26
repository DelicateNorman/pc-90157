"""Exact scalar checks for half-degrees (9,9,10)."""
from fractions import Fraction as Q
from math import comb
def mixed():
    den=12039113061949436112
    nums=[102602059891112537808,1498357390355047482,2050887514642995,
          647695982399200,94254018729342472,835007928141255297,40452446813972132264]
    largest=0
    for j in range(19):
        b=[]
        for r in range(19):
            z=comb(18-j,r)*comb(19-j+r,r)
            b.append((-1)**r*(z-sum((-1)**i*comb(18-i,r-i)*b[i] for i in range(r))))
            assert b[r]==sum((-1)**l*comb(18-j,l)*comb(19-j,l)*comb(j,r-l) for l in range(r+1))
        val=b[16]*den+sum(b[r]*n for r,n in zip((1,3,7,8,14,15,17),nums,strict=True))
        largest=max(largest,val)
    assert largest==6703018141438381684896<560*den and min(nums)>0
    for j in range(4):
        assert (3-j)*(36-j)<=34+Q(2,35)*comb(3-j,2)*comb(37-j,2)
    assert 34+Q(6*560,35)==130
    return Q(largest,den)

def overlap():
    P=Q(39,100)**2
    def gap(t):
        b=(1-t)*Q(36,171)-t*Q(9,19)
        c=t*Q(90,342)+(1-t)*Q(36*45,171*153)
        return P*(1-b)*(1-c)-c*(1+b)
    assert 3*P>(1-P)*Q(90,342)
    b=(gap(1)-gap(-1))/2
    a=gap(1)-b-gap(0)
    assert a>0 and 4*a*gap(0)>b*b
    return gap(-b/(2*a))

def x(u):
    return u*(u-Q(3,4))/(u-Q(1,8))**2

def G(v):
    return (Q(1,2)+Q(9,10)*v)/4/(Q(19,20)*v*v-(2*v-1)/4)

s=Q(3,4);k=Q(607,100);L=Q(369,100);V=Q(484,10);R=Q(865,10)
a,b,c=Q(528,10000),Q(6,1000),Q(9,1000)
def bound(u,v):
    return a+b*(2*k-u-v)+c*(k-u)*(k-v)

def cells():
    todo=[(s,k,s,k,0)]
    count=dep=0
    while todo:
        l,h,r,t,d=todo.pop()
        if l>t:continue
        count+=1
        dep=max(dep,d)
        assert d<24
        H=min(h,t)
        # x increases, G decreases. The first argument cannot exceed the second.
        gap=bound(H,t)-G(max(l,r))*(1-(1-x(H))*(1-x(t)))-L*(2-x(l)-x(r))/(2*V)
        if gap>=0:continue
        u=(l+h)/2;v=(r+t)/2
        for p,q in [(l,u),(u,h)]:
            for y,z in [(r,v),(v,t)]:todo.append((p,q,y,z,d+1))
    assert bound(s,s)>=L/V
    return count,dep

def implications():
    H=Q(3112,525)
    assert H==Q(550,84)-Q(31,50)
    assert (3*H+1)*10/31<k
    assert Q(1570426,2415)/Q(285532,483)==Q(11,10)
    assert (Q(55,64)+Q(17,2)*Q(9,28))*40/39<L
    assert Q(17,2)**2*400/39<750
    assert 2*a*V>L
    assert 2*(a*V**2+2*b*R*V+c*R**2)<483
    A=Q(221,1000);B=Q(147,1000)
    assert 34<=4*63*B
    assert Q(1,2)+3*A-Q(130,4*63)-Q(54,100)-Q(4,100)>Q(67,1000)
    u=(3*B*Q(36,52))**2/(4*Q(54,100))
    v=(3*B*(1-Q(272,52*53)))**2*V/(4*Q(4,100))
    assert u*483<21 and v+u*750<81
    return u*483,v+u*750

def check():
    return mixed(),overlap(),cells(),implications()
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
