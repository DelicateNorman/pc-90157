"""Independent high-precision check of the cap hypotheses and new exterior examples."""
from decimal import Decimal as D, localcontext
from math import comb, prod
from check16 import control


def check(m,s,etas,ds):
    r,k,l=3,6,m-9
    coords=(r,k,l)
    sig=D(s)/1000
    odds=[D(i)/(m-i) for i in coords]
    p=[D(comb(i,2))/comb(m-i,2) for i in coords]
    root=(1+(1-8*prod(odds)).sqrt())/2
    assert 1>sig>root
    # Leading eigenvalue of the 3-by-3 off-diagonal matrix, using
    # the positive root of x^3 - x sum(p_i p_j) - 2 p_0 p_1 p_2.
    a=sum(p[i]*p[i-1] for i in range(3))
    b=2*prod(p)
    x=1+a+b
    for _ in range(50):x-=(x**3-a*x-b)/(3*x*x-a)
    assert x<sig and abs(x**3-a*x-b)<D('1e-60')
    gaps=[]
    for i in (0,1):
        t=coords[i]
        r0=(odds[i-1]*odds[i-2]).sqrt()
        eta=D(etas[i])/1000
        d=D(ds[i])/1000
        gaps.append(eta+2*((eta-r0)/(1-r0)).sqrt()-3*sig/(2-sig))
        z=(t+1)*(m-t)-m*(1-eta**2)
        a0=(z/d).sqrt()
        b0=(t*(1-d/(t+1))).sqrt()
        gaps.extend((a0-2*(1+D(1)/t)*b0,t-a0*b0))
    assert min(gaps)>D('0.00001')
    print(m,'smallest of six margins',min(gaps),flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with localcontext() as ctx:
        ctx.prec=75
        check(28,835,(862,750),(3550,5420))
        check(29,842,(868,760),(3570,5480))
    for kind in ('generic','stationary','trial'):
        control(3,6,10,kind)
