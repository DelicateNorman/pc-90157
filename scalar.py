"""Exact scalar proof for twenty.md, no numerical optimization or CAS."""
from fractions import Fraction as Q
from itertools import pairwise

a,b,h,k,r = [Q(j,100000) for j in (137,-4510,1658,15130,22770)]
K=Q(297,40)
u0=h/k

def coef(poly,degree,l,g):
    # Interpolate (1+s)^degree G((l+gs)/(1+s)) at s=0,...,degree.
    values=[(1+j)**degree * poly((l+g*j)/(1+j)) for j in range(degree+1)]
    result=[Q(0)]*(degree+1)
    for j,val in enumerate(values):
        terms=[val]
        for i in range(degree+1):
            if i==j:continue
            terms=[(c-i*d)/(j-i) for c,d in zip([Q(0)]+terms,terms+[Q(0)])]
        result=[x+y for x,y in zip(result,terms)]
    # One more distinct rational argument, to catch interpolation errors.
    assert sum(x*Q(1,2)**j for j,x in enumerate(result))==Q(3,2)**degree*poly((2*l+g)/3)
    return result

def row(i,u):
    w=k*u-h
    V=a+(Q(2,5)+b)*u+r*u*u
    if i==1:
        return Q(1,25)+w/2,V+w/10
    if i==2:
        return Q(1,25)+w,V+w*(u+Q(3,5))
    assert i==3
    return Q(1,25)+2*w/3,V+w*(Q(3,5)-2*u/3+2*K/(3*u))

def amgm(i,u):
    A,B=row(i,u)
    return 4*u*u*A-B*B

def endpoint(i,u):
    A,B=row(i,u)
    D=1+5*u/6 if i==2 else (18-10*u+10*K/u)/13
    z=1 if i==2 else u*u
    return z*(u*u-A*D*D), z*(u*u+A*D*D-B*D)

def verify():
    parts=[]
    def test(G,n,l,g):
        assert g>l
        v=coef(G,n,Q(l),Q(g))
        assert min(v)>0
        parts.append(v)
    test(lambda u: -row(1,u)[1],2,0,Q(1,2000))
    for i,cuts in [(1,[Q(1,2000),Q(1,25),u0]),
                   (2,[u0,Q(4,25),Q(1,5),Q(1,4),Q(1,2)])]:
        for l,g in pairwise(cuts):
            test(lambda u:amgm(i,u),4,l,g)
    for i,n,l,g in [(2,3,Q(1,2),Q(20117,10000)),(3,5,Q(20116,10000),Q(12,5))]:
        for j in range(2):
            test(lambda u:endpoint(i,u)[j],n,l,g)
    assert 190*a+15*b+r*Q(33,5)-Q(27,25)==Q(331,50000)
    assert (r-Q(6,35))*Q(43,34)-5*k+Q(24,35)==Q(907,2380000)
    assert h/10>a
    print("scalar certificate:",len(parts),"interval tests,",sum(map(len,parts)),"positive coefficients")
    print("independent gap terms",Q(331,50000),Q(907,2380000))

if __name__=="__main__":
    verify()
