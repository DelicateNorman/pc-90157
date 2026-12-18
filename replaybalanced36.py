"""Second derivation by the alternating projection and two-copy coordinates."""
from math import comb as C
import sympy as s
from verifybalanced36 import rows

def solve(k):
    d = 2*k
    N = 3*d
    # All even two-copy strings j=0,2,...,d.
    t = C(d,2)
    n = C(N,2)
    J = s.Rational(3*t*t,3*t+n)
    F0 = s.factorial(2*k)**3 / (s.factorial(k)**3 * s.factorial(3*k))
    # Careful: the ordered partitions have (3k)!/(k!)^3 terms.
    assert F0 == (s.factorial(3*k)/s.factorial(k)**3)**2 / C(3*k,k)**3
    cols = [s.Matrix([sum((-1)**l*C(d-j,l)**2*C(j,i-l)
                          for l in range(i+1)) for j in range(0,d+1,2)])
            for i in range(d+1)]
    e = cols[0]
    assert all(cols[i]==cols[d-i] for i in range(k))
    assert s.Matrix.hstack(*cols[:k+1]).det()
    theta = []
    for i in range(d):
        # Direct kernel projector: sum of (-1)^r D^r C^r /
        # (r! (N-2i+2)...(N-2i+r+1)).
        theta.append(sum(((-1)**r*s.binomial(d-i+r,r)**2 /
                          s.binomial(N-2*i+r+1,r)*cols[i-r]
                          for r in range(i+1)),s.zeros(k+1,1)))
    F,S = [s.Matrix([C(d-j,d-r)*C(2*d-j-r,d-r)
                     for j in range(0,d+1,2)]) for r in (0,2)]
    x = s.Symbol('x')
    a = s.Rational(1,3)
    U = s.Rational(d*(N-d+2),2*N)
    h = (t-U)/(n-1)
    # Construct the Hermite interpolant from its roots of contact.
    q = s.cancel((x*x - (x-h)**2*(U-x)*a**2/((a+h)**2*(a+U)))/(x+a))
    r,l,c = s.Poly(q,x).all_coeffs()
    assert r>0 and q.subs(x,U)==U**2/(U+a)
    H = s.Matrix.hstack(e,*theta[1::2])
    b = s.Symbol('b')
    g = H.inv()*(F0*(n*c*e+t*l*e+r*cols[2])+b*(F-F0*e)-S)
    assert g[0]==0
    cond = [x>=0 for x in g[2:]]+[b<J]
    if k in rows:
        z,*expected = rows[k]
        v = [x.subs(b,z) for x in g[2:]]
        assert v==expected and all(x>0 for x in v) and J>z
        print(k, "exact coefficients", *v)
    else:
        assert k==7 and s.reduce_inequalities(cond,b)==s.false
        print("k=7: no feasible b for this certificate")
if __name__=="__main__":
    for k in range(2,8):
        solve(k)
