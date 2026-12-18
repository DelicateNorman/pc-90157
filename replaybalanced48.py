"""Independent reconstruction on the two-copy strings, plus scalar identities."""
from math import comb as C
import sympy as s
from verifybalanced48 import system, solve

def positive_on_ray(t,x,start):
    num,den = s.cancel(t).as_numer_denom()
    for poly in (num,den):
        q = s.Poly(poly.subs(x,x+start),x)
        assert min(q.all_coeffs())>=0 and q.TC()>0

def scalar():
    x,t,u,H,L,b = s.symbols("x t u H L b")
    a,h = s.Rational(1,3),s.Rational(1,10)
    g = (u+a)/(9*u*u/2-u+s.Rational(1,2))
    positive_on_ray(-s.diff(g,u),u,2)
    positive_on_ray(s.diff(g,u,2),u,2)
    expr = 3*u**2*t-u+(u-a)**2*t/(2*a)-(1-t)*a
    assert s.cancel(expr-(u+a)*(t/g-1))==0
    alpha = a**2/(h+a)**2
    Q = (1-alpha)*u-alpha*h*h/a+alpha*(u-h)**2/(b+a)
    assert s.factor(u**2/(u+a)-Q-alpha*(u-h)**2*(b-u)/((b+a)*(u+a)))==0
    ell = 1/(L-x+a)
    cost = (x-h)**2*(ell-1/(x+a))
    assert s.cancel(cost-(ell-ell.subs(x,L/2))*(L+2*a)*(x-h)**2/(x+a))==0
    positive_on_ray(s.diff((x-h)**2/(x+a),x),x,2)
    print("scalar contact, endpoint interpolation and curvature verified")

def rate(m,n,j):
    # Expand all products instead of using the backward recursion.
    ans,weight = 0,1
    for r in range(j,n//2+1):
        ans += weight*(1+s.Rational(7*(n-2*r),40*r))
        weight *= 1-s.Rational(4*r+4,r*(2*m-n-(n%2)+2*r+2))
        assert 0<weight<=1
    return ans

def replay(k):
    d = 2*k
    N = 3*d
    m = N//2
    a,h = s.Rational(1,3),s.Rational(1,10)
    H,L = [(s.Rational(91,20),7),(s.Rational(261,50),s.Rational(15,2))][k-7]
    # Direct quadratic at the proposed cap.
    cap = H*(H-a)-2*s.Rational(k*(2*k+1)-m,9)-2*m*a*a/9
    assert cap>0
    g = lambda y: 2*(3*y+1)/(3*(9*y*y-2*y+1))
    assert g(H)+g(L-H)<s.Rational(7,40)
    V,B,C2 = rate(m,d,3),rate(m,d-1,1),rate(m,d-1,2)
    c1,c2 = 1-s.Rational(4,2*k+2),1-s.Rational(3,2*k+3)
    # In the other direction, L forces T2 >= lo*L, but T3 <= V*T2.
    lo = (L-1-4*B/(3*L))/c1
    assert lo>1+c2*V and (lo-1-c2*V)*lo*L>2*B*C2/3
    print(k,"direct T2 contradiction and cap",cap)

    def v(f):
        return s.Matrix([f(j) for j in range(0,d+1,2)])
    D = [v(lambda j:C(d-j,d-r)*C(2*d-j-r,d-r)) for r in range(d+1)]
    P = [v(lambda j:sum((-1)**l*C(d-j,l)**2*C(j,i-l)
                          for l in range(i+1))) for i in range(d+1)]
    assert all(P[i]==P[d-i] for i in range(k))
    assert s.Matrix.hstack(*P[:k+1]).det()!=0
    e = P[0]
    def project(i):
        # Alternating expression for the squared norm of the kernel projection.
        return sum(((-1)**l*s.Rational(C(d-i+l,l)**2,C(N-2*i+l+1,l))*P[i-l]
                    for l in range(i+1)), s.zeros(k+1,1))
    F0 = s.factorial(2*k)**3/(s.factorial(k)**3*s.factorial(3*k))
    t,n = C(d,2),C(N,2)
    F,S = D[0],D[2]
    for side in (0,1):
        x = H if side else L*s.Rational(1,2)
        b = L-x
        # Hermite contact at h and interpolation at b.
        u = s.Symbol("u")
        fun = u*u/(u+a)
        line = fun.subs(u,h)+s.diff(fun,u).subs(u,h)*(u-h)
        poly = line+(u-h)**2*(fun-line).subs(u,b)/(b-h)**2
        r,l,c = s.Poly(poly,u).all_coeffs()
        T = r*P[2]+(l*t+n*c+(fun-poly).subs(u,x))*e
        target = F0*T + s.Rational(3*t*t,3*t+n)*(F-F0*e) - S
        start = 9 if k==8 and side==0 else 7
        cols = [e,F-F0*e]+[project(i) for i in range(start,d,2)]
        for i in ([4,10] if start==9 else [4]):
            cols.append(v(lambda j:C(2*(d-j),d-j)*int(i==j)))
        cols.append(P[1]-d*a*e)
        M = s.Matrix.hstack(*cols)
        ans = M.inv()*target
        assert M*ans==target and min(ans[:-1])>0
        assert ans[:-1]==solve(system(k,side))
        print(k,side,"agreement",len(ans)-1,"constant",ans[0])
if __name__=="__main__":
    scalar()
    for k in [7,8]:
        replay(k)
