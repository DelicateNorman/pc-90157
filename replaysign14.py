"""Direct fourth moments and monotone bounds on closed intervals."""
from fractions import Fraction as R
from functools import cache
from math import comb as C


@cache
def signs(m,r,s,k):
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(43,25)**2
    s,k=[R(int(v.numerator),int(v.denominator)) for v in (s,k)]
    minus=k-R({28:41,29:42,38:29,39:36}[m],1000)
    plus=2*k-minus
    assert 0<minus<plus and k<1
    p=q=h=R(1)
    charges=[]
    for j in range(16-r):
        p*=R(r-j,m-r-j)
        q*=R(16-r-j,m-16+r-j)
        h*=R(m-16-j,16-j)
        assert minus*plus>p*q
        charges.append(h*(p*plus+q*minus+(2 if j else -2)*p*q)/(minus*plus-p*q))
    D=max(charges[1:])
    B=max(charges)
    T=3*s/(2-s)
    assert 1<T<3
    # Complete the square by evaluating at its critical point.
    def high(z):
        a=(T-z)/2
        t=(plus-minus)*a/(2*(1+k))
        return k+a*a-z-t*t-(minus*(a+t)**2+plus*(a-t)**2)/2
    if m>32:
        bound=R({38:3074,39:3079}[m],10000)
        def cost(y):return (y+R(1,5000))**2/bound
        lam=R(5*m,6*(m-2))*(charges[0]-charges[1])
        common=B-lam
        assert charges[0]==B and lam>0 and common>0
        assert common==charges[1]+R(m-12,5*m)*lam
        assert max(charges[2:])+R(7*m-36,5*m)*lam<common
        def upper(l,h):return common*(1-l*l)+lam*(cost(h)+h*h/10)
        for t in (R(0),cost(k)*25/86,k):
            assert 1-R(11,10)*(k-t)**2-cost(k)-min(cost(k),R(86,25)*t)>R(6,5)*(R({38:441,39:463}[m],1000)+(k-t)**2-k*k)
    else:
        def upper(l,h):return D*(1-l*l)+(B-D)*h*(h+R(7,5))
    for j in range(4096):
        u=k+(1-k)*j/4096
        v=u+(1-k)/4096
        if high(u)>=0:
            assert high(u)*upper(u,v)<(T-v)**2*(1-v)**2/2
    return True


def powers():
    from replayshortpower32 import approximate,expression,COEF,positive
    approximate(COEF)
    for m,a in ((39,3079),(38,3074)):
        assert 16*(m-16)*16<169*m
        p=expression(COEF,m)
        p[()]-=R(a-2985,10000)
        assert positive(p)==135751
        print('Newton',m,len(p),135751)
