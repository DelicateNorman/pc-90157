"""One mixed pair determines the optimizer on the two remaining intervals."""
from verifystrip67 import P,m,C,K,system,det
from math import prod


def expressions(k):
    l=m-4-k
    x=4
    j=[x,k,l]
    h=m-k
    s=C(x,2)/C(h,2)
    t=C(l,2)/C(h,2)
    L=1-1/C(2*m,2)
    def g(a):return a*(m-a)/(m-1)
    b=x*l/(h-1)
    assert not (b+s*g(k)-g(x)).a and not (b+t*g(k)-g(l)).a
    beta=k*(m+1-k)/((k+x)*(l+1))
    delta=1-beta*b/((1-beta*t)*g(k))
    def mean(a):return C(2*a,2)/C(2*m,2)
    assert not ((beta*mean(x+k)-mean(k))-(1-beta*t)*g(k)*delta*L).a
    assert not (C(2*x,2)-s*C(2*h,2)-b).a
    S=s*g(k)/g(x)
    T=t*g(k)/g(l)
    M=C(2*k,2)/g(k)
    B=(S+T)*delta/(1+delta)
    d=(k+1)*(m-k)/m
    G=k*(m-k)/m
    eta=1-9/m
    sigma=1-K(26,5)/m
    y=3*sigma/(2-sigma)
    u=(y-eta)**2
    o=[a/(m-a) for a in j]
    z=[C(a,2)/C(m-a,2) for a in j]
    return [1-beta*t,delta,1-delta,1-S,1-T,1-B,M-1,
            sigma**2-sigma+2*prod(o),sigma**2-z[0]*z[1],
            sigma**3-sigma*sum(z[i]*z[i-1] for i in range(3))-2*prod(z),
            y-eta,4*eta-u,(4*eta-u)**2-o[0]*o[2]*(4-u)**2,
            (1-B)*G*(1-eta**2)-L*d*(d+G)*B*(M-1)]


def mixed(k):
    rows,_=system(k)
    return det([[r.get((0,2,h),K(0)) for h in range(1,9)] for r in rows[14:22]])


def prove(k,base):
    values=expressions(k)
    d=mixed(k)
    assert (d.a.degree(),d.b.degree())==(10,26)
    values.append(-d)
    count=0
    for q in values:
        for p in (q.a,q.b):
            v=p(P([base,1]))
            assert v[0]>0 and min(v.coeffs())>0
            count+=len(v)
    print('k',k,'m >=',base,len(values),'positive fractions;',count,'strict signs')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    prove(8,350)
    prove(9,200)
