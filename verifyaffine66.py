"""Interval and purity checks in 66 orbitals."""
from fractions import Fraction as Q
from math import comb as C

def purity(n):
    rate=Q({11:30,13:24,15:49,17:85,19:97,21:85,23:144,25:198,27:228,29:234,31:239,33:335}[n],6)
    tests=[]
    for j in range(1,n+1,2):
        b=[]
        for r in range(4):
            y=C(n-j,r)*C(n-j+r,r)
            b.append((-1)**r*(y-sum((-1)**i*C(n-i,r-i)*b[i]for i in range(r))))
        tests.append(b[3]+rate*(b[1]-Q(n*n,66)))
    return max(tests)

from tables66 import triples,thresholds,params
def bound(i,stage=0,subtract=0,table=params):
    k,lim,_,aff,_,scalar=table[i][stage]
    K=Q(k,100);h=Q('.11')
    S,sv,sr=aff
    S-=subtract
    V,R=lim[-2:]
    s=Q(scalar[0],100)
    a,b,c,D=[Q(z,100000)for z in scalar[1:]]
    cap=Q(2*max(triples[i])-1,3)
    assert min(a,b,c,D)>0 and Q(1,3)<s<K
    j=triples[i]
    assert K>sum(Q(t*(34-t),99)for t in j)-Q(thresholds[i][1],1000)
    assert max(j)*2-1<=3*cap
    tau=1-Q(2,34-min(j))
    L=65*h*h+cap*(s-2*h)
    assert L>0
    def line(x,y):return a+b*(2*K-x-y)+c*(K-x)*(K-y)
    def r(t):return 1-t*(t-s)/(t-h)**2
    def g(t):
        return max((Q(1,3)+z*t)/(Q(1,2)-t+(Q(3,2)+3*z)*t*t) for z in (tau,))
    assert line(s,s)>=D and 2*h<s
    stack=[(s,K,s,K,0)]
    boxes=depth=0
    while stack:
        u,v,t,z,d=stack.pop()
        if z<u:continue
        v=min(v,z);t=max(t,u)
        boxes+=1;depth=max(depth,d)
        assert d<35
        if line(v,z)>=max(g(t)*(1-i*j)+D*(i+j)/2 for i in (r(u),r(v)) for j in (r(t),r(z))):continue
        for x,y in [(u,(u+v)/2),((u+v)/2,v)]:
            for p,q in [(t,(t+z)/2),((t+z)/2,z)]:
                stack.append((x,y,p,q,d+1))
    least=S
    for flag in (0,1):
        for y in (0,R):
            def gap(v):
                return S+(sv*(v-V)+sr*(y-R))/Q(1000)-2*(a*v*v+2*b*v*y+c*y*y+flag*v*(L-D*v))
            least=min(least,gap(0),gap(V))
            if flag*D>a:
                u=(4*b*y+2*flag*L-Q(sv,1000))/(4*(flag*D-a))
                if 0<u<V:least=min(least,gap(u))
    assert least>0,(i,least)
    return boxes,depth,least

def check():
    for i in range(len(triples)):
      for stage in range(len(params[i])):
        _,lim,mix,_,z,scalar=params[i][stage]
        assert len(lim)==5 and len(mix)==3 and len(z)==8 and min(z+lim+mix)>0
        for k,V,m in zip(triples[i],lim[:3],mix,strict=True):
            p=2*k
            assert V*purity(p+1)<m*m
            L=62-p
            for j in range(4):
                assert (3-j)*(64-p-j)<=L+Q(2,L+1)*C(3-j,2)*C(65-p-j,2)
        print('product boxes, depth and slack',i,stage,bound(i,stage))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
