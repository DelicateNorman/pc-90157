"""Degree-nine paired-phase tests on two slices close to half filling."""
from fractions import Fraction as Q
from math import comb,factorial
from shortpower32 import square,moments,mix,mul,certificate
N=16
A=Q(1,10)
ERR=Q(1,2500)
KERNEL=[Q(x,10**13) for x in [0,15798433670396,0,-6563765046437,0,810033157198,0,-44870628823,0,1078073999]]

def expand(f,M):
    C=Q({30:1080,31:1073}[M],1000)
    VAR=Q(N*(M-N),M*(M-1))
    u=square(moments([0]+f,0,M),0,M)
    total={p:x for (p,_,_),x in moments(mul(f,f),0,M).items()}
    a,b,c=[square(moments(f,i,M),i,M) for i in range(3)]
    e1=mix((1/VAR,b),(-N*N/(M*VAR),a))
    k=Q(comb(M-4,N-2),comb(M,N))
    e2=mix((1/k,c),(-Q(comb(N,2)**2,comb(M,2))/k,a),
           (-(N-1)**2*VAR/(M-2)/k,e1))
    v=1/(C*(M-2)/M-1)
    w=1/(C*(2*M-6)/M-1)
    return mix((1/VAR,u),(w-1/A,a),(w,e1),(w-v,e2),(-w,total))



def sine(f):
    tau=Q(79,50)
    edge=Q(279,100)
    assert all(Q(16*(m-16),m)<edge**2 for m in (30,31))
    z=[(-1)**(k//2)*tau**k/factorial(k) if k%2 else Q(0) for k in range(28)]
    for i,x in enumerate(f):z[i]-=x
    error=(edge*tau)**29/factorial(29)
    h=edge/32
    for j in range(32):
        a=j*h
        t=[sum(z[k]*comb(k,i)*a**(k-i) for k in range(i,28))*h**i/comb(27,i) for i in range(28)]
        for l in range(28):
            assert abs(sum(comb(l,i)*t[i] for i in range(l+1)))+error<ERR



def slices():
    sine(KERNEL)
    for m,k,c,L,loss in [(30,365,1080,3150,155),(31,349,1073,3127,213)]:
        K=Q(k,1000)
        P=expand(KERNEL,m)
        n,b=certificate(P)
        assert b>L*100000 and n==135751
        V=(K+ERR)**2/Q(L,10000)
        y=K-25*V/86
        assert 0<y<K
        for a in (0,y,K):
            assert K*K-a*a+Q(1000,c)*(1-Q(11,10)*a*a-V-min(V,Q(86,25)*(K-a)))>Q(loss,1000)
        print('marked',m,len(P),n,b)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    slices()
