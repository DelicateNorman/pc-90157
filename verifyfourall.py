"""Bivariate identity for the four-particle cut. SymPy, with assertions."""
from functools import cache
from math import comb
from pathlib import Path
import json
import sympy as s

if not __debug__:
    raise RuntimeError('enable assertions')

k,m=s.symbols('k m')
N=2*m
X,Y,Z=range(3)
half=(2,k,k+2)
deg=tuple(2*i for i in half)
slots=[(a,b,i) for a in range(3) for b in range(a,3)
       for i in range(1,5 if a==X and b>X else 3)]
symbols=s.symbols('t:17')
one=symbols[0]
trace=dict(zip(slots,symbols[1:],strict=True))


def C(a,b):
    return s.prod(a-i for i in range(b))/s.factorial(b)


def T(a,b,i):
    return one if i==0 else trace[min(a,b),max(a,b),i]


def S(a,b,r):
    return sum((-1)**i*C(deg[b]-i,r)*T(a,b,i) for i in range(5))


@cache
def Q(b,i):
    return T(X,b,i)-sum(comb(j,i)**2*Q(b,j)/C(N-4-deg[b]+2*j,j-i)
                        for j in range(i+1,5))


def weights():
    def coef(i,j):
        return sum((-1)**l*comb(4-j,l)*C(deg[Z]-j,l)*comb(j,i-l)
                   for l in range(i+1))
    A=s.Matrix(5,5,coef)
    return A.inv()*s.Matrix([T(X,Z,i) for i in range(5)])


@cache
def M(a,b,r):
    return T(a,b,r)-sum(C(deg[a]-j,r-j)*C(deg[b]-j,r-j)*M(a,b,j)/C(N-2*j,r-j)
                        for j in range(r))


def system():
    F=S(X,Y,0)
    f=C(k+2,2)*(m-k)*(m-k-1)/(m*(m-1))
    w=weights()
    eq=[T(a,X,1)+T(a,Y,1)-T(a,Z,1) for a in range(3)]+[T(X,Z,4)-F]
    iq=[F-f*one,Q(Y,1),Q(Y,3),w[1],w[3],Q(Z,3),M(X,X,1),M(Y,Y,1)]
    h=[i*(m-i)/(m-1) for i in half]
    J=s.Matrix([[-h[Y]/h[X],1,0],[-h[Z]/h[X],0,1]])
    B=J*s.Matrix(3,3,lambda a,b:M(int(a),int(b),2))*J.T

    off=sum((-1)**i*comb(i,2)*T(X,Y,i) for i in range(2,5))
    G=s.Matrix([[S(Y,X,2),off],[off,S(X,Y,2)]])
    v=s.Matrix([6,C(2*k,2)])
    d=C(2*k+4,2)
    upper=(G-(F-f*one)*v*v.T/d)/f
    z=s.Matrix([C(2,2),C(k,2)])/C(k+2,2)
    P=s.eye(2).row_join(-z)
    U=s.Matrix(3,3,lambda a,b:T(int(a),int(b),2))
    r=(k+2)*(m-k-1)/m
    A=upper-(z*v.T+v*z.T-d*z*z.T)*one-P*U*P.T/r
    def entries(H):return [H[0,0],2*H[0,1],H[1,1]]
    L,b=s.linear_eq_to_matrix(eq+iq+entries(B)+entries(A),symbols)
    assert L.shape==(18,17) and b.is_zero_matrix
    return L


def read():
    raw=json.loads(Path(__file__).with_name('fourall.json').read_text())
    assert len(raw)==18
    out=[]
    for t in raw:
        assert all(type(v)==int for item in t for v in item)
        assert all(a>=0 and b>=0 and c for a,b,c in t)
        p=s.Poly.from_dict({(a,b):c for a,b,c in t},(k,m),domain='ZZ')
        assert p.length()==len(t)
        out.append(p)
    assert all(p.total_degree()<=18 for p in out)
    return out


def positive(w):
    u,v=s.symbols('u v')
    counts=[]
    @cache
    def term(a,b):
        return s.Poly(u+2,u,v)**a*s.Poly(2*u+6+v,u,v)**b
    shifted=[sum(c*term(a,b) for (a,b),c in p.terms()) for p in w]
    for A in shifted[4:13]+[shifted[14],shifted[15],shifted[17]]+[
            shifted[i]*shifted[i+2]-shifted[i+1]**2 for i in (12,15)]:
        assert A.TC()>0 and min(A.coeffs())>0
        counts.append(A.length())
    return counts


def poly(x):return s.Poly(x,k,m,domain='QQ')


def cleared(L):
    D=m*(m-1)*(m-2)**2*k*(k-1)*(k+1)**2*(k+2)**3*(k+3)*(k+4)
    D*=s.prod(2*k+i for i in (1,3,5))*s.prod(m-k+i for i in range(-2,3))
    D*=(2*m-2*k+1)*(2*m-2*k-3)
    den=poly(D)
    @cache
    def lift(x):
        a,b=s.cancel(x).as_numer_denom()
        f=den.exquo(poly(b))*poly(a)
        assert f.total_degree()<=25
        return f
    return [[lift(z) for z in r] for r in L.tolist()]


def run():
    w=read()
    print('sign counts:',*positive(w))
    rows=cleared(system())
    print('total degrees:',max(t.total_degree() for t in w),
          max(p.total_degree() for row in rows for p in row))
    for column in zip(*rows,strict=True):
        assert sum(y*z for y,z in zip(w,column,strict=True) if z).is_zero
    print('17 exact bivariate identities')


if __name__=='__main__':
    run()
