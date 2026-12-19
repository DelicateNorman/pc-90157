"""Sharp-cut overlap tests with different prices on the short slots."""
from fractions import Fraction as R
from math import comb as C,prod
def coeff(f,lo,hi,n):
    # Newton forward differences in i=n*x followed by conversion to Bernstein
    v=[f(lo+(hi-lo)*j/n) for j in range(n+1)]
    p=[R(0)]*(n+1);q=[R(1)]
    for j in range(n+1):
        for i,w in enumerate(q):p[i]+=v[0]*w
        v=[y-x for x,y in zip(v,v[1:])]
        q=[(n*y-j*x)/(j+1) for x,y in zip(q+[0],[0]+q)]
    return [sum(p[j]*C(i,j)/C(n,j) for j in range(i+1)) for i in range(n+1)]

def overlap(m,r,sigma,k):
    # A_0 is priced at k-e and A_1 at k+e.
    offset={5:100,6:70,7:35}
    e=R(offset[r],1000)
    assert 0<e<k<1
    T=3*sigma/(2-sigma)
    assert 1<T<3
    def price(i):
        p,q,h=[R(C(j,i),C(m-j,i)) for j in [r,16-r,m-16]]
        det=k*k-e*e-p*q
        assert det>0
        sign=-1 if i==1 else 1
        return h*((k+e)*p+(k-e)*q+sign*2*p*q)/det
    D=max(price(i) for i in range(2,17-r))
    B=max(price(1),D)
    a,b,c,d=[R(C(16,i),C(m,i)) for i in range(1,5)]
    t=a-7*b+12*c-6*d
    assert t<0 and 3*(b-2*c+d)+t/m<(1+R(7,5)**2)*(a-b)**2
    def f(y):
        X=(T-y)/2
        M=D*(1-y*y)+(B-D)*(y*y+R(7,5)*y)
        return (k+(1-k+e*e/(1+k))*X*X-y)*M-2*X*X*(1-y)**2
    for j in range(16):
        lo=k+(1-k)*j/16
        hi=lo+(1-k)/16
        assert max(coeff(f,lo,hi,4))<0,(r,m,j)
    return B,D
