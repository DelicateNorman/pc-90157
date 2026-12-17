"""Exact arithmetic for the 24-orbital mixed comparison, no symbolic algebra."""
from fractions import Fraction as Q
from math import comb


def strings(k,l):
    return comb(k,l)*comb(k+l,l)

def harmonics():
    # Solve the triangular system for the coefficient of string k=2.
    b=[]
    for k in range(11):
        c=int(k==2)-sum(v*strings(k,l) for l,v in enumerate(b))
        b.append(Q(c,strings(k,k)))
    assert b==[0,0,Q(1,6),-Q(1,4),Q(2,7),-Q(25,84),Q(25,84),
               -Q(7,24),Q(28,99),-Q(3,11),Q(75,286)]
    assert sum(b[l]*strings(10,l) for l in range(11))==0
    assert sum(b[l]*strings(10,l) for l in range(10))!=0
    row=[]
    for j in range(6):
        # Direct recurrence for the squared norm contributed by origin j.
        p=[Q(0)]*j+[Q(1)]
        for i in range(j+1,6):
            p.append(p[-1]*Q((11-i)**2,(i-j)*(25-j-i)))
        p+=p[-2::-1]
        S=[sum((-1)**i*comb(10-i,r)*v for i,v in enumerate(p)) for r in range(11)]
        proj=sum(w*v for w,v in zip(b,S[::-1]))
        row.append(S[2]+Q(14058,83)*proj-Q(17421,2158)*S[0])
    assert row==[Q(16793,166),Q(16071,11039),0,-Q(2145,1411),0,-Q(1188,581)]
    print("combination of moment rows:",*(str(x) for x in row))
    return row,b

def inverse(n):
    M=[[Q(comb(n,i)*j**i*(n-j)**(n-i),n**n) for i in range(n+1)]
       +[int(i==j) for i in range(n+1)] for j in range(n+1)]
    for i in range(n+1):
        M[i]=[Q(a,M[i][i]) for a in M[i]]
        for j in range(n+1):
            if j!=i:M[j]=[a-M[j][i]*b for a,b in zip(M[j],M[i])]
    return [r[n+1:] for r in M]

F0=Q(147,22)
cap=Q(19380,3289)

def sign(R,w,j,limit=Q(81,10)):
    z=Q(1,5)+w*(29*R-2)/(65*R)
    x=11*R*z*z/6
    L=(21*R-1)/(6*R+9)
    t=(L*(1+x)-7*R*z/2)/(L-Q(1,2))
    a=(25*x/4+Q(5,6))*(1+x)
    if j==0:
        return R**2*(36*R-11)*(a-25*x*t/2)
    B=5*(F0*R+1-cap/9)+15-Q(190,36)-limit-Q(77,5)/R
    return R**3*(36*R-11)**2*(B-18*t*(a-25*x*t/4))

def bern(n,m,j,limit=Q(81,10)):
    # Recover the tensor Bernstein coefficients from rational evaluation.
    A,B=inverse(n),inverse(m)
    vals=[[sign(1+Q(i,5*n),Q(k,m),j,limit) for k in range(m+1)] for i in range(n+1)]
    def apply(A,M):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*M)] for row in A]
    C=apply(A,vals)
    D=apply(B,list(zip(*C)))
    for t,w in [(Q(1,3),Q(2,7)),(Q(3,11),Q(1,9))]:
        def basis(r,k,s):
            return comb(r,k)*s**k*(1-s)**(r-k)
        assert sign(1+t/5,w,j,limit)==sum(basis(n,i,t)*basis(m,k,w)*D[k][i]
                                for i in range(n+1) for k in range(m+1))
    return [v for row in D for v in row]

def verify():
    row,b=harmonics()
    L=Q(245,33)*Q(comb(18,2)*comb(16,2),comb(24,2)*comb(10,2))
    M=Q(63,11)*Q(comb(20,2)*comb(14,2),comb(24,2)*comb(10,2))
    assert M/F0==Q(247,207)<Q(6,5) and L/Q(98,11)==Q(85,69)
    assert cap==Q(56,11)*Q(comb(20,2)*comb(18,2),comb(24,2)*comb(14,2))
    assert F0==Q(comb(7,2)**2,comb(12,2))
    assert Q(17421,2158)<Q(81,10) and (row[0]+row[1]*Q(5,6))/F0<Q(77,5)
    assert Q(25,4)*Q(11,125)<Q(5,6)
    assert Q(5,6)*(1+Q(11,125))**2<1
    assert 5*(F0+1-cap/9)+15-Q(190,36)-18>Q(81,10)+Q(77,5)
    for j,(n,m) in enumerate([(5,4),(8,6)]):
        v=bern(n,m,j)
        assert min(v)>0
        print(n,m,len(v),"positive coefficients, minimum",min(v))
    assert min(bern(8,6,1,Q(21,2)))<0
    # The crossing Q=85/69 is the positive root of this quadratic.
    a,c,d=21*69,-69-8*85,-12*85
    assert c*c-4*a*d==6472921
    assert a*(Q(75931,10000)/F0)**2+c*Q(75931,10000)/F0+d>0
    print("ratios",M/F0,L/Q(98,11),"negative control rejected")

if __name__=="__main__":
    verify()
