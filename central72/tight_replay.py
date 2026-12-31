"""Independent scalar checks by direct intervals. Uses the original G denominator."""
from gmpy2 import mpq as Q
def g(t):
    a=Q(1,3)
    return (a+t*Q(13,14))/(a+(t-a)**2/(1-a)+Q(39,14)*t*t)
def compare(edge,slope,purity):
    H=Q(1819,250); K=Q(182,25)
    T=H+edge
    # Diagonal deviations, two list discrepancies and traceless square.
    price=Q(1,2)/3
    dp=price*(Q(2,18)+Q(4,36))
    dh=price*(Q(2,54)+Q(4,36))
    c=1/dp+1/dh+Q(2)+9*purity
    first=(9*T-2)**2/648
    loss=((9*T-2)/12)**2/c
    assert first+loss>T+Q(2,9)+(6*g(T/2)+2*g(edge))/9
    h=Q(11,100); L=Q(71)*h*h+Q(35,3)*(Q(1,3)-2*h)
    assert (2*L+Q(16,9))*82 < (K-4)*(11+slope*82)
    stack=[(Q(4),Q(13,2)),(Q(13,2),H)]
    count=0;small=100
    while stack:
        t,u=stack.pop()
        w=(u-h)**2
        rho=(K-u)*(t-h)**2
        if rho>82:continue
        gamma=g(t) if u<=Q(13,2) else Q(789,500)/(t*t)
        z=2*w*w*(gamma-Q(1,36))
        b=(4*w*g(t)+2*L+4*(K+edge-t)/9)/(t-edge)
        gap=11+slope*rho-z-max(0,b-slope)*(82-rho)
        if gap>0:
            count+=1;small=min(small,gap)
        else:
            assert u-t>Q(1,10**7)
            stack.extend([(t,(t+u)/2),((t+u)/2,u)])
    return count,float(small)
if __name__=='__main__':
    assert __debug__
    print(compare(Q(23,20),Q(187,100),Q(9,2)))
    print(compare(Q(1),Q(91,50),Q(1,4)))
