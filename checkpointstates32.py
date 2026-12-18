"""Exact tests on both sides of the central split, and on the threshold itself."""
from fractions import Fraction as Q
from math import comb


def trial(m,parts):
    # Orthogonal branches on disjoint sets of pairs, with given squared amplitudes.
    assert sum(k for k,p in parts)<=m and sum(p for k,p in parts)==1
    D=[]
    P=Q(0)
    for k,p in parts:
        assert k>=16 and p>0
        u=16*p/k
        P+=2*k*u*u
        D.append(((k-15)*u,1))
        D.append((240*p/k/(k-1),comb(2*k,2)-1))
    assert sum(t*n for t,n in D)==496
    y=Q(2)
    d=16-Q(240,m)-Q(600,m*m)
    v=Q(240,m*(m-1))
    delta=P-Q(512,m)
    gap=delta-Q(1,25)
    assert delta>=0
    cubic=sum((t-v)**2*(t-y)*n for t,n in D)-v*v*y*(comb(2*m,2)-sum(n for t,n in D))
    if delta==0 and len(parts)==1:
        # The nonpairing cap is essential, even at zero centered purity.
        assert max(t for t,n in D)>d
        assert cubic>(d-v)**2*(d-y)
    else:
        assert max(t for t,n in D)<=d
        if gap<=0:
            assert sum(max(0,t-y)*n for t,n in D)<=d-y
            assert cubic<=(d-v)**2*(d-y)
    return (gap>0)-(gap<0)


def check():
    eps=Q(1,10**12)
    for t in range(11,14):
        k=t*t
        for i in (-1,0,1):
            p=Q(1,2)+Q(t,160)+eps*i
            assert trial(2*k,[(k,p),(k,1-p)])==i
    for m in (220,221,239,242,260,309,310,338,349,350):
        assert trial(m,[(m,Q(1))])==-1
        # Concentrate on slightly fewer pairs, still below the nonpairing cap.
        assert trial(m,[(m-3,Q(1))])==-1
    for m,k,sign in ((220,216,1),(350,340,1),(350,341,-1)):
        assert trial(m,[(k,Q(1))])==sign
    print("threshold equalities, perturbations, ordinary cap controls, subsets",3,6,10,13)


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    check()
