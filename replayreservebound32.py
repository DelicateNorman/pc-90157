"""Independent upper bounds with a squared recurrence and rational angular boxes."""
try:
    from gmpy2 import mpq as R
except ImportError:
    from fractions import Fraction as R
from math import isqrt
from functools import cache
S=1<<42


def top(v):
    a=isqrt(int(S*S*v//1))
    assert a*a<=S*S*v<(a+1)**2
    return R(a+1,S)


def cap(m,k):
    return R(k*(m+1-k),m)


def one(m,H,edge):
    C=cap(m,16)
    D=cap(m-2,15)
    delta=R(H,m*m)
    z=C-delta
    b=R(m-31,m-1)
    r=1/(4*z-4)
    assert z>D and 2*r<1 and 2*z>cap(m-1,16)
    # Relax b+(1-b)r to b in the denominator of the occupation estimate.
    p=(cap(m-1,16)*(1-r)-z*(1-2*r))/b
    P=cap(m-1,15)*p
    assert 0<p<1
    length=delta/(C-D)
    record=0
    for j in range(96):
        right=length*(j+1)/96
        mass=1-length*j/96
        leftdef=delta*(96-j)/96
        # Since f_k=m^2/[(m-k)(m+1-k)], all f_k times deficits coincide.
        w=leftdef/(mass*(1-R(15,m))*(1-R(16,m)))
        B=R(0)
        for k in range(2,17):
            previous=cap(m,k-1)-w*R((m-k+2)*(m-k+1),m*m)
            assert previous>cap(m,k-2)
            lead=R(k*m,m+1-k)
            second=R((k-1)*m,m+2-k)
            # Three squares under the triangle inequality.
            value=top(w)+top(lead*w*r)+top(lead*second*r*r*(1+B))
            B=value*value
        A=top(B*mass)
        G=top(w*mass)+top(r*P*R(m*m,(m-15)**2))
        N=top(min(C*right,5*right+delta))
        slope=2*A*top(right)
        scale=1+D*right/(z-D*right)
        for a,b0 in angles():
            cost=(A*a)**2+slope*a*b0+scale*(G*b0+N)**2
            record=max(record,cost)
    assert record<edge,(m,H,float(record))
    return record


@cache
def angles():
    # The first coordinate decreases, the second increases on 0..1.
    n=96
    return [(R(n*n-i*i,n*n+i*i),R(2*(i+1)*n,n*n+(i+1)**2)) for i in range(n)]


def test():
    records=[]
    for h,x in enumerate((2,R(12,5),R(14,5),R(16,5),R(37,10),R(21,5)),4):
        v,m=max((one(m,200*h,x),m) for m in range(130,99,-1))
        records.append((200*h,m,int(-(-v*10**8//1))))
    assert R(500,100**2)<R(1,10)
    return 31*6*96**2,records


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(test())
