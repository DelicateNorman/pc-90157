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
from rangeparams66 import data,gain,initial
import replaymixedrange66 as mx
def transitions(n,tail):
    V=[[0]*9 for i in range(10)]
    vol=R(f(n)*f(8)**2*f(n-16),f(n-8)**2*f(16))
    for j in range(1,9):
        m=n-2*j
        t=vol/(metric(n-2,7)*metric(m,8-j))
        V[j+1][j]=up(t*metric(m-2,15-j)*R((j+1)*(n-j),n))
        V[j][j]=up(t*metric(m,16-j)*R(4*j*(n-j),n*m*m))
        V[j-1][j]=up(t*metric(m+2,17-j)*R(j*(n+1-j),n*(m+1)**2*(m+2)**2))
    W=[v[3:]for v in V[3:]]
    x=[R(1)]*6
    for i in range(22):
        w=dot(zip(*W),dot(W,x))
        x=[R(1+int(y/w[0]*2**42),2**42)for y in w]
    assert all(a<tail**2*b for a,b in zip(dot(zip(*W),dot(W,x)),x))
    return V
def prove(m,k):
    tail=R([513,521,528,534,539,544,548][m-33],1000)
    v=transitions(m,tail)
    K=R(m*(m-1),30*(m-8))
    p=c=R(1);a=[];h=[]
    for i in range(8):
        p*=R(8-i,m-8-i)
        c*=R(m-16-i,16-i)
        a.append(p);h.append(c*p)
    assert max(a[2:])==a[2] and max(h[2:])==h[2]
    assert k-a[1]>(1+k)*h[1]
    assert (1+a[0]-2*K*a[0])+(K*(1+a[0])-2)*a[0]>0
    assert 1+a[0]-2*K*a[0]>0 and a[0]>k>a[1]>a[2]>0 and K*k<1
    d=[(1+k)/(k+s)for s in [1,a[0],a[1],-a[2],-a[1]]]
    g=[up(h[j]) for j in (0,1,2,1)]
    t=up((1-k)*(a[0]-k)/(1-K*k)**2)
    # order s, imag2, tail, real2
    W=[[g[0],0,0,0],[0,v[2][1],0,0],[v[1][2],0,v[3][2],v[2][2]],[0,v[2][3],tail,v[2][3]],[0,v[2][2],v[3][2],0]]
    W=[[x*t for x in r]for r in W]
    def entry(i,j,z,u):
        B=int(i==j)-sum(w*r[i]*r[j]for w,r in zip(d,W))
        M=g[i]*d[i+1]*W[i+1][j]
        N=g[j]*d[j+1]*W[j+1][i]
        T=M+N if {i,j}!={1,3} else abs(M-N)
        A=int(i==j)*(1-d[i+1]*h[[0,1,2,1][i]])
        return A*(1-z)*(1-u)-T*(z+u-2*z*u)/2+B*z*u
    def cover(l,r):
        if all(pos([[entry(i,j,z,u) for j in range(4)]for i in range(4)]) for z,u in [(l,l),(l,r),(r,r)]):return 1
        assert r-l>R(1,1024)
        mid=(l+r)/2
        return cover(l,mid)+cover(mid,r)
    print('direction cells',m,cover(R(0),R(1)))
    return a,h

def small(m,A,h,k,q,X,cost,v):
    x0=(1-A[0])/(1+A[0])
    assert 1>x0>R(1,2)>X>0 and A[0]<=1-2*A[0]
    B=[]
    for i,p in enumerate(A):
        assert q>p and (i==0 or 2*h[i]+p<=1-2*A[0])
        B.append(h[i]*(q+(-p if not i else p))/(q*q-p*p))
    a=cost*(m-2)/m-1
    b=cost*(2*m-6)/m-1
    assert b>a>0
    base=max((x+t*B[0])/(1+t) for i,x in enumerate(B[1:])for t in [b if i else a])
    assert B[0]>base>0
    for x in (X,x0):
        assert 2*x*x>k*B[0]
        top=R(-1)
        for i in range(4096):
            l=k*R(i-2048,2048)
            r=l+k/2048
            Q=q+(1-q)*x*x-l
            w=v+R(13,100)*max(l*l,r*r)
            assert w+k*k<1
            M=base*(1-min(l*l,r*r))+(B[0]-base)*w
            top=max(top,Q*M-x*x*(1-r)**2)
        print('extrema',m,x,float(top))
        assert top<0

def phases():
    for m in range(33,40):
        k,X,cost,t,edge,eps,L,q=[R(i,10000) for i in data[m]]
        eps/=100
        L/=10
        A,h=prove(m,k)
        nu=R(16*(m-16),m*(m-1))
        assert nu*(m-1)<edge*edge and nu*R(49,25)>L*(2-R(32,m))**2
        g=[100*v for v in initial[m]]
        mx.coupon(g,eps,t,edge=edge)
        H=cost*(m-2)/m-1
        J=cost*(2*m-6)/m-1
        E=mx.expression(g,m)[0]
        W={p:(s-100*a/13-u/H-v/J)*R(7,10)**(sum(p)-2*len(p)) for p,(s,a,_,u,v) in E.items()}
        W[()]-=L
        assert mx.positive(W)==194580
        v=(k+eps)**2/L
        small(m,A,h,k,q,X,cost,v)
        U=R(gain[m],100)
        if m!=38:
            w=R(1,20) if m==39 else k
            assert cost*(15*(m-16)+m*w*w-U)<m*(1-R(113,100)*w*w-2*v)
        else:
            t=R(6,25);g=R(31,10)
            assert mx.moment(m)<g
            b=t*(1-g*t*t/6)
            r=t**4*g/4-(t**2/2-t**4*g/24)**2
            assert 0<k<b and k*k<b*b*(1-k*k) and r>0
            for i in range(6144):
                l,y=k*i/6144,k*(i+1)/6144
                z=k-l*(1-t*t/2)
                u=(b*z+up(r*((b*b+r)*(1-l*l)-z*z)))/(b*b+r)
                assert 330+38*(y*y-(1-R(113,100)*y*y-v-min(v,u*u))/cost)<U
        print('gain replay',m,U)
    mx.prove()
if __name__=='__main__':phases()
