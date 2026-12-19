from fractions import Fraction as R
from math import factorial as f,isqrt
def up(x):
    return R(1+isqrt(int(x*2**112)),2**56)
def metric(m,q):
    return f(q)*f(m)//f(m-q)
def dot(A,x):return [sum(a*b for a,b in zip(r,x)) for r in A]
def pos(A):
    while A:
        p=A[-1][-1]
        if p<=0:return False
        A=[[t-u[-1]*v/p for t,v in zip(u[:-1],A[-1][:-1])]for u in A[:-1]]
    return True
def transitions():
    V=[[0]*9 for i in range(10)]
    vol=R(f(40)*f(8)**2*f(24),f(32)**2*f(16))
    for j in range(1,9):
        m=40-2*j
        t=vol/(metric(38,7)*metric(m,8-j))
        V[j+1][j]=up(t*metric(m-2,15-j)*R((j+1)*(40-j),40))
        V[j][j]=up(t*metric(m,16-j)*R(4*j*(40-j),40*m*m))
        V[j-1][j]=up(t*metric(m+2,17-j)*R(j*(41-j),40*(m+1)**2*(m+2)**2))
    W=[v[3:]for v in V[3:]]
    x=[R(1)]*6
    for i in range(22):
        w=dot(zip(*W),dot(W,x))
        x=[R(1+int(y/w[0]*2**42),2**42)for y in w]
    assert all(1000**2*a<552**2*b for a,b in zip(dot(zip(*W),dot(W,x)),x))
    assert V[2][1]<R(558,1000) and V[1][2]<R(215,1000)
    assert V[2][2]<R(545,1000) and V[3][2]<R(425,1000) and V[2][3]<R(152,1000)
    return V
def prove():
    v=transitions()
    k=R(231,1079)
    p=c=R(1);a=[];h=[]
    for i in range(8):
        p*=R(8-i,32-i)
        c*=R(24-i,16-i)
        a.append(p);h.append(c*p)
    assert max(a[2:])==a[2] and max(h[2:])==h[2]
    assert k-a[1]==(1+k)*h[1]
    assert (1+a[0]-2*R(13,8)*a[0])+(R(13,8)*(1+a[0])-2)*a[0]>0
    d=[(1+k)/(k+s)for s in [1,a[0],a[1],-a[2],-a[1]]]
    g=[up(h[j]) for j in (0,1,2,1)]
    t=up((1-k)*(a[0]-k)/(1-R(13,8)*k)**2)
    # order s, imag2, tail, real2
    W=[[g[0],0,0,0],[0,v[2][1],0,0],[v[1][2],0,v[3][2],v[2][2]],[0,v[2][3],R(69,125),v[2][3]],[0,v[2][2],v[3][2],0]]
    W=[[x*t for x in r]for r in W]
    def entry(i,j,z,u):
        B=int(i==j)-sum(w*r[i]*r[j]for w,r in zip(d,W))
        M=g[i]*d[i+1]*W[i+1][j]
        N=g[j]*d[j+1]*W[j+1][i]
        T=M+N if {i,j}!={1,3} else abs(M-N)
        if i==j==3:
            assert T==0
            return B
        if i==3 or j==3:return ((z+u)*B-(2-z-u)*T)/2
        A=int(i==j)*(1-d[i+1]*h[i if i<2 else 2])
        return A*(1-z)*(1-u)-T*(z+u-2*z*u)/2+B*z*u
    def cover(l,r):
        if all(pos([[entry(i,j,z,u) for j in range(4)]for i in range(4)]) for z,u in [(l,l),(l,r),(r,r)]):return 1
        assert r-l>R(1,1024)
        mid=(l+r)/2
        return cover(l,mid)+cover(mid,r)
    print('scaled cells',cover(R(0),R(1)))
def short():
    k=R(2141,10000)
    q=R(53,100)
    p=w=R(1);A=[]
    for r in range(1,9):
        p*=R(9-r,33-r);w*=R(25-r,17-r)
        assert q>p
        assert 2*p*w+p<=R(1,2) if r>=2 else p==R(1,4)
        A.append(p*w*(q+(-p if r==1 else p))/(q*q-p*p))
    assert (1-R(1,4))/(1+R(1,4))==R(3,5)
    y=R(1,2)
    base=max((x+h*A[0])/(1+h) for i,x in enumerate(A[1:])for h in [R(8 if not i else 134,125)])
    assert A[0]>base>0
    for x in (R(113,250),R(3,5)):
        assert 2*x*x>k*A[0]
        top=R(-1)
        for i in range(4096):
            l=k*R(i-2048,2048)
            h=l+k/2048
            Q=q+(1-q)*x*x-l
            w=R(214175,1000000)**2/R(3159,10000)+R(13,100)*max(l*l,h*h)
            assert w+k*k<1
            M=base*(1-min(l*l,h*h))+(A[0]-base)*w
            top=max(top,Q*M-x*x*(1-h)**2)
        print('extrema',x,float(top))
        assert top<0
if __name__=='__main__':prove();short()
