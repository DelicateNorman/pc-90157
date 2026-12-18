"""The two six-form identity, by symbolic cancellation in the dimension."""
import sympy as s

if not __debug__:raise RuntimeError('enable assertions')

u=s.Symbol('u')
m=u+7
N=2*m
b=N-12

def C(q,r):return s.prod(q-j for j in range(r))/s.factorial(r)


def rows():
    z,x,y,t=s.symbols('z x y t')
    h=[z,*s.symbols('h1:7')]
    a=[z,x,y,t,y,x,z]
    def S(v,q,r):
        return sum((-1)**j*C(q-j,r)*v[j] for j in range(7))
    F=S(a,6,0)
    T=S(h,b,0)
    f=20*(m-3)*(m-4)*(m-5)/(m*(m-1)*(m-2))
    M=[]
    for r in range(4):
        M.append(a[r]-sum(C(6-i,r-i)**2*M[i]/C(N-2*i,r-i) for i in range(r)))
    Q={}
    for i in range(6,0,-1):
        Q[i]=h[i]-sum(C(j,i)**2*Q[j]/C(N-6-b+2*j,j-i) for j in range(i+1,7))
    d=C(N-6,2)
    r=4*(m-3)/m
    w=6/((m-3)*(m-4))
    mixed=15*z-5*x+y
    hole=(C(N,2)-12*(N-1)+66)*z+(N-12)*x+y
    G=(S(h,6,2)-225*(F-f*z)/d)/f+(-30*w+d*w*w)*z-(y-2*w*mixed+w*w*hole)/r
    return [z,x,y,t]+h[1:],[2*x+h[1]-6*z,T-F,h[5]-2*h[6],F-f*z,
        S(h,b,1)-b*b*T/(b+6),Q[1],Q[3],M[1],M[3],G]


def coeff():
    a=22*m**4-215*m**3+791*m**2-1396*m+1068
    c=8*m**4-77*m**3+285*m**2-515*m+390
    return [-30,9*(m+2)/(m-3),s.Rational(9,13),a/((m-4)*(2*m-7)*(m-3)**2),
        s.Rational(5,2),s.Rational(119,2),s.Rational(504,55),
        16*c/((m-2)*(2*m-3)*(m-3)**2),2*(m-6)*(m-5)*(m-1)/((m-4)*(m-3)**2),
        16*(m-5)*(m-4)*(m-3)/(m*(m-2)*(m-1))]


def run():
    if not __debug__:
        raise RuntimeError('enable assertions')
    v,w=rows()
    A,b0=s.linear_eq_to_matrix(w,v)
    assert b0.is_zero_matrix and A.shape==(10,10)
    def P(t):return s.Poly(t,u,domain='QQ')
    den=P(m*(m-1)*(m-2)*(m-3)**2*(m-4)*(2*m-7)*(2*m-3))
    assert min(den.all_coeffs())>0
    for q in coeff()[3:]:
        for t in s.cancel(q).as_numer_denom():
            assert min(P(t).all_coeffs())>0
    print('seven positive multipliers on m>=7')
    degrees=[]
    for row in (s.diag(*coeff())*A).T.tolist():
        terms=[]
        for q in row:
            a,b=s.cancel(q).as_numer_denom()
            z=P(a)*den.exquo(P(b))
            degrees.append(z.degree())
            terms.append(z)
        assert sum(terms).is_zero
    print('ten identities, highest cleared degree',max(degrees))


if __name__=='__main__':
    run()
