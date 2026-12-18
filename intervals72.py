"""Independent fixed-point interval check using natural interval extensions."""
from math import isqrt, comb as C
from verifybalanced72 import bands

S=10**14
def asbox(x):
    if isinstance(x,I):return x
    assert type(x)==int
    return I(x*S,x*S)
class I:
    __slots__=('a','b')
    def __init__(self,a,b):
        assert a<=b
        self.a=a
        self.b=b
    def __add__(x,y):
        y=asbox(y)
        return I(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):
        return I(-x.b,-x.a)
    def __sub__(x,y):return x+-y
    def __rsub__(x,y):return -x+y
    def __mul__(x,y):
        y=asbox(y)
        z=(x.a*y.a,x.a*y.b,x.b*y.a,x.b*y.b)
        return I(min(z)//S,-((-max(z))//S))
    __rmul__=__mul__
    def __truediv__(x,y):
        y=asbox(y)
        assert y.a>0
        return x*I(S*S//y.b,-((-S*S)//y.a))
    def __rtruediv__(x,y):return asbox(y)/x
    def __pow__(x,n):
        assert n==2
        return x*x

def mn(x,y):return I(min(x.a,y.a),min(x.b,y.b))
def sqrt(x):
    assert x.a>=0
    return I(isqrt(S*x.a),isqrt(S*x.b)+1)
def pos(x):return I(max(0,x.a),max(0,x.b))
def rat(a,b):
    return I(a*S//b,-((-a*S)//b))
p=24
a=rat(1,3)
m=36
g=rat(1,m)
j=1-g
k=1-2*g
def t(r,b):return rat(C(p-r,b-r),C(2*p-2*r,b-r))
t42,t62,t64=t(2,4),t(2,6),t(4,6)
h,h2,h4,h6=[rat(i*(m-i+1),m) for i in (12,13,14,15)]

def lower(x,d,aims):
    b=x+a
    y=rat(23,25)
    e=(a+y*x)/((x-a)**2/(2*a)+a+y*x*x/a)
    assert (e-g).a>0 and (2*g-e).a>0
    o=sqrt((e-g)*g)
    w=o*sqrt(rat(262,25)-x+a)
    V=(p*e-2*a)*sqrt(asbox(2))
    Dlo=b*(b+a-2*e)+d*(d-3*V)
    Dhi=mn(b*h4,b*(b+a-2*g)+(d+V)*(d+2*V))
    R=x*(x-a-2*e)+d*(d-V)
    R6=(x-2*a-6*e)*R+(x-a-2*e)*d*d-2*(x-a-2*g)*d*V-(sqrt(h)*V/2+2*w)**2
    L=Dlo*(1+Dlo/b-28*e)
    f=d+2*V
    z=d+3*V
    extra=(b+a-2*g)*(d+V)*z+h2*f*z+2*w*sqrt(h2)*(3*f+z)+12*w*w
    U=mn(Dhi*h6,(b+2*a-6*g)*Dhi+extra)
    if min(Dlo.a,L.a,R.a,R6.a)<=0:return False
    k2=sqrt(h2)*f+2*w
    q4=mn(sqrt(pos(h4-Dlo/b)),k2/sqrt(Dlo))
    q6=mn(sqrt(pos(h4*h6-L/b)),((x+3*a-6*g)*k2+h4*(sqrt(h2)*z+6*w))/sqrt(L))
    c=(276-x)/(1128-b)
    v=x/b-c
    # Regroup the constant projections before subtracting.
    f4=sqrt(Dhi)
    f6=sqrt(U)
    a4=R/f4-t(0,4)*f4-t42*(6*(c-t(0,2))*f4+2*v*(j*f4+q4*w))
    a6=R6/f6-t(0,6)*f6-t62*(15*(c-t(0,2))*f6+3*v*(k*f6+2*q6*w))
    cost=5*a4+a6
    if cost.a<=0:return False
    ctop=10*t42*(j*q4+o*sqrt(h4))+3*t62*(k*q6+2*o*sqrt(h4*h6))
    rest=C(28,2)*(2*e*(5*t42+3*t62*sqrt(h6)))**2
    s=5+3*t64*(k+2*o)*sqrt(h6)
    term=2*j*s**2+C(30,2)*(6*t64*e)**2+24*s*t64*e*o*sqrt(h6)+24*j*k
    return all((cost**2-z*(term+(ctop**2+rest)/p)).a>0 for p,z in aims)

def check(entry):
    l,u,_,_,_,parts,_,_=entry
    aims=[(rat(p,100),rat(z,1000)) for p,z in set((t[2],t[3]) for t in parts if t[2])]
    if not aims:return 0
    pending=[(I(l*S//1000,u*S//1000),I(0,5*S))]
    count=0
    while pending:
        x,d=pending.pop()
        if lower(x,d,aims):
            count+=1
            continue
        def thirds(q):
            assert q.b-q.a>100
            l=(2*q.a+q.b)//3
            u=(q.a+2*q.b)//3
            return (I(q.a,l),I(l,u),I(u,q.b))
        if (x.b-x.a)*8>d.b-d.a:
            pending.extend((z,d) for z in thirds(x))
        else:
            pending.extend((x,z) for z in thirds(d))
    return count
if __name__=="__main__":
    count=0
    for i,row in enumerate(bands):
        boxes=check(row)
        count+=boxes
        if boxes:print(i,boxes,flush=True)
    print("independent terminal boxes",count)
