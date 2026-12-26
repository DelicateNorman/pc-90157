"""Interval and purity checks in 62 orbitals."""
from fractions import Fraction as Q
from math import comb as C

def purity(n):
    rate=Q({15:49,17:85,19:97,21:85,29:234}[n],6)
    tests=[]
    for j in range(1,n+1,2):
        b=[]
        for r in range(4):
            y=C(n-j,r)*C(n-j+r,r)
            b.append((-1)**r*(y-sum((-1)**i*C(n-i,r-i)*b[i]for i in range(r))))
        tests.append(b[3]+rate*(b[1]-Q(n*n,62)))
    return max(tests)

def bound(a=Q('.039')):
    K=Q('6.44');s=Q('.45');h=Q('.11')
    b=Q('.0042');c=Q('.0101');D=Q('.054')
    L=61*h*h+9*(s-2*h)
    assert L==Q('2.8081')
    def line(x,y):return a+b*(2*K-x-y)+c*(K-x)*(K-y)
    def r(t):return 1-t*(t-s)/(t-h)**2
    def g(t):
        return max((Q(1,3)+z*t)/(Q(1,2)-t+(Q(3,2)+3*z)*t*t) for z in (Q(11,12),Q(23,25)))
    assert line(s,s)>=D and 2*h<s
    stack=[(s,K,s,K,0)]
    boxes=depth=0
    while stack:
        u,v,t,z,d=stack.pop()
        if z<u:continue
        v=min(v,z);t=max(t,u)
        boxes+=1;depth=max(depth,d)
        assert d<22
        if line(v,z)>=max(g(t)*(1-i*j)+D*(i+j)/2 for i in (r(u),r(v)) for j in (r(t),r(z))):continue
        for x,y in [(u,(u+v)/2),((u+v)/2,v)]:
            for p,q in [(t,(t+z)/2),((t+z)/2,z)]:
                stack.append((x,y,p,q,d+1))
    for flag in (0,1):
        def gap(v):
            return 325-2*(a*v*v+2*b*v*55+c*55**2+flag*v*(L-D*v))
        assert min(gap(0),gap(52))>=0
        if flag*D>a:
            u=(4*b*55+2*flag*L)/(4*(flag*D-a))
            if 0<u<52:assert gap(u)>=0
    return boxes,depth
def check():
    for p,V,m in [(14,36,141),(16,52,211),(18,64,276),(20,70,327),(28,150,799)]:
        assert V*purity(p+1)<m*m
        L=58-p
        for j in range(4):
            assert (3-j)*(60-p-j)<=L+Q(2,L+1)*C(3-j,2)*C(61-p-j,2)
    print('product boxes, depth',bound())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
