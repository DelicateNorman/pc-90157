"""Independent symbolic checks for balanced54.md. Needs SymPy and assertions."""
from math import comb as C, factorial as fact
import sympy as s
from verifybalanced54 import solve, systems, recursion

Q = s.Rational
a,h,H,L,r = Q(1,3),Q(1,10),Q(589,100),Q(204,25),Q(11,2)
N,p = 54,18
n,t = C(54,2),153
u,x,v,b = s.symbols("u x v b")
phi = u**2/(u+a)
eta = u/(u+a)
G = 2*(3*u+1)/(3*(9*u**2-2*u+1))

def positive(expr,t,v):
    num,den = s.cancel(expr).as_numer_denom()
    for z in (num,den):
        q = s.Poly(z.subs(t,t+v),t)
        assert min(q.all_coeffs())>=0 and q.TC()>0

def rate(y):
    return s.cancel((eta.subs(u,y)-eta.subs(u,h))/(y-h))

def poly(t):
    line = phi.subs(u,h)+(u-h)*phi.diff(u).subs(u,h)
    return s.cancel(line+(u-h)**2*(phi-line).subs(u,t)/(t-h)**2)

def scalar():
    positive(-G.diff(u),u,Q(1,2))
    positive(G.diff(u,2),u,Q(1,2))
    positive(((u-h)**2/(u+a)).diff(u),u,3)
    positive(((u-h)**2/(u+a)).diff(u,2),u,3)
    positive(((u-3)*(u-h)**2/(u+a)).diff(u,2),u,3)
    assert s.cancel(phi-poly(b)-rate(b)**2*(u-h)**2*(b-u)*(b+a)/(u+a))==0
    approx = eta.subs(u,h)+rate(b)*(u-h)
    assert s.cancel(2*u*approx-(u+a)*approx**2-poly(b)
                    -rate(b)**2*(u-h)**2*(b-u))==0
    val = (phi-poly(L-x)).subs(u,x)
    slope = s.cancel(val/(1/(L-x+a)-1/(L/2+a)))
    assert s.cancel(slope+((a/(a+h))**2)*(L+2*a)*(x-h)**2/(x+a))==0
    positive(-s.cancel(val.subs(x,L+a-1/v)).diff(v,2),v,1/(L/2+a))
    print("curvature, secant residual and interpolation verified")

def rec(D,e,t1):
    # The degree D of the sphere cancels in the ratio of the two moments.
    def c(d,j):
        sym = Q(fact(j)*fact(D-1),fact(D+j))
        norm = 1/s.binomial(D+j,j+1)
        ell = 27-(d+1)//2+j+1
        assert norm/sym==j+1
        return 1-2*norm/(sym*ell*j)
    def rate_bound(d,j):
        y,z = 0,1
        for i in range(j,d//2+1):
            y += z*(1+e*(d-2*i)/i)
            z *= c(d,i)
        return y
    Z = [s.S.One, t1]
    E = 2*D*a
    for j in range(1,6):
        E *= rate_bound(p-1,j)
        Z.append((Z[j]**2/Z[j-1]-Z[j]-E/j)/c(p,j))
    assert min(Z)>0 and Z[-1]>Z[-2]*rate_bound(p,6)
    assert [z/w for z,w in zip(Z[1:],Z)]+[rate_bound(p,6)]==recursion(D)
    print(D,"directions: five direct steps verified")

def solve_alt():
    # Coordinates are squared two-copy string weights. Take the mixed
    # constraint q_1=6 as an extra column and work on the full space.
    def vec(fn):
        return s.Matrix([fn(j) for j in range(0,p+1,2)])
    q = [vec(lambda j:sum((-1)**l*C(p-j,l)**2*C(j,i-l)
                             for l in range(i+1))) for i in range(p+1)]
    assert s.Matrix.hstack(*q[:10]).det()!=0
    assert all(q[i]==q[p-i] for i in range(10))
    e = q[0]
    def theta(i):
        return sum(((-1)**l*Q(C(p-i+l,l)**2,C(N-2*i+l+1,l))*q[i-l]
                    for l in range(i+1)),s.zeros(10,1))
    F,S = [vec(lambda j:C(p-j,p-i)*C(2*p-j-i,p-i)) for i in (0,2)]
    f = Q(fact(18)**3, fact(9)**3*fact(27))
    J = Q(t*t,t+n*a)
    def rem(y):
        d,l,c = s.Poly(poly(L-y),u).all_coeffs()
        T = d*q[2]+(t*l+n*c+(phi-poly(L-y)).subs(u,y))*e
        return (S-J*(F-f*e))/f-T
    col = [e,F-f*e,*[theta(i) for i in range(9,16,2)],
           *[vec(lambda j:C(2*p-2*j,p-j)*int(i==j)) for i in (4,6,12)],q[1]-6*e]
    M = s.Matrix.hstack(*col)
    d,z = rate(L-H),rate(H)
    w = q[2]+(n*h*h-2*h*t-(r-h)**2)*e
    K0 = G.subs(u,r)*((H-h)**4*z*z*e+(H-h)**2*(d*d+z*z)*w)
    K1 = 22*d*d*G.subs(u,L-H)*w
    Q0 = 18*Q(17,25)**2*Q(5,12)
    alpha = 3*(eta.subs(u,h)-h*d)+Q(9,10)
    power = Q(2*(36-3),4)/z
    # The final expression dominates the unit cost of the spectral remainder.
    assert power>22*Q0
    targets = [-rem(L-3),-rem(r),Q(27,500)*(Q(337,5)*e-q[2])-rem(H),
               alpha*theta(3)-power*rem(H)-Q0*(K0+K1)]
    for i,(test,target) in enumerate(zip(systems(),targets)):
        v = M.inv()*target
        assert M*v==target and min(v[:-1])>0
        assert v[:-1]==solve(test)
        print("row",i+1,"9/9 agree; smallest",min(v[:-1]))

if __name__=="__main__":
    scalar()
    rec(2,Q(163,1000),L)
    rec(3,Q(237,1000),Q(99,10))
    rec(4,Q(352,1000),s.Integer(12))
    solve_alt()
