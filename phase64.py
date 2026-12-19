"""Half-filled sine and cosine tests: marked moments on the slice."""
from fractions import Fraction as Q
from shortpower32 import square,moments,mix,mul
from harmonicphase70 import F,H,approx,certify
from outerbound32 import up
from math import floor

P=[Q(x,10**13) for x in [0,16796630610826,0,-7881617646554,0,1093800242997,0,-67173313897,0,1737247901]]
nu=Q(8,31)
K=Q(167,500)
V=Q(1771,5000)
L=Q(3167,10000)
radius=Q(14,25)

def polys(p=P,f=F,h=H):
    def mean(g):return {k:x for (k,i,j),x in moments(g,0,32).items()}
    def sq(g,i):return square(moments(g,i,32),i,32)
    assert not any(mean(p).values())
    first={k:x/nu for k,x in sq(p,1).items()}
    sine=mix((1/nu,sq([0]+p,0)),(Q(15,14),first),(-Q(15,14),mean(mul(p,p))))
    phase=mix((1,sq(h,0)),(1/nu,sq([0]+f,0)),(-1,mean(mul(h,h))),(-1,mean(mul(f,f))))
    return sine,mean(h),mean([0]+f),phase

def cell(l,h):
    lower=min(Q(23342,100),Q(23567,100)-64*h*h)
    g=h*h+(240-lower)/32
    r=1-h*h-V-Q(16,15)*g
    if r>V or r>Q(86,25)*(K-l):return True
    if r<=0:return False
    return 92626*l+35829*(up(r)-Q(1,10**10))>33402+100000*up(g*Q(16,15)*Q(101,10000))

def cover(l,h):
    if cell(l,h):return 1
    assert h-l>Q(1,10**8),(float(l),float(h))
    b=(l+h)/2
    return cover(l,b)+cover(b,h)

def phases():
    e=Q(82,100000)
    assert (K+e)**2<V*L and K*K<4*nu*radius**2*V
    D=Q(283,100)
    assert D*D>8
    print('errors',approx(P,Q(42,25),e,D,1),approx(F,Q(19,25),Q(1,100000),Q(3),1),approx(H,Q(19,25),Q(1,100000),Q(3),0))
    s,h,f,b=polys()
    s={k:x*radius**(sum(k)-2*len(k)) for k,x in s.items()}
    a,x,y,z=map(certify,(s,h,f,b))
    print('lower',a,x,y,z)
    assert a>316700000 and x>926260000 and y>0 and y*y>nu*358290000**2 and z>-10100000
    print('amplitude cells',cover(Q(0),K))

if __name__=='__main__':phases()
