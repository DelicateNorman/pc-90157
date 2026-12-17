"""Check the all-m scalar algebra in extension.md, in characteristic zero."""
from sympy import symbols, factor, Rational as Q

h, r, x, t, s, u, z = symbols("h r x t s u z")
m = 1+1/h
poly = s*(1+2*h)*u**2 - (2*h+h**2)*s**2*u + h**2*s**3 - u**3
assert factor(poly - (s-u)*(u-h*s)**2) == 0
bound = (1+2*h)*(3*t/2-x*r) - (2*h+h**2)*x*(2+r) + h**2*x*(2*m-1-r)
rhs = 2-4*t+2*x-2*x*r+2*bound
F = 6*(m-2)*(m-3)/(m*(m-1))
C = 2-10*h+6*h**2
# Exact certificate: each summand is nonnegative on the theorem's domain.
gap = C*(2/(1+h)-x) + 4*x*(1+h)**2*(r-1/m) + (1-6*h)*(t-2*h*x)
assert factor(F-rhs-gap) == 0
assert factor(C.subs(h,Q(1,6)-z) - (Q(1,2)+8*z+6*z*z)) == 0
assert factor(F - ((m-2)*(m-3)/2)**2/(m*(m-1)*(m-2)*(m-3)/24)) == 0
assert factor((F-rhs).subs({x:2/(1+h),r:1/m,t:4/m})) == 0
assert factor(F-rhs-gap+x*(r-1/m)) != 0
print("cubic, exact gap, C(1/6-z), paired row sum and paired saturation: passed")
print("m = 5..10: (F, coefficient of t in upper bound)")
for n in range(5,11):
    print(n, F.subs(h,Q(1,n-1)), 6*Q(1,n-1)-1)

# Independently check both Cauchy deficits at the two-particle endpoint
# as sums of squares, on real inputs (imaginary parts add another copy).
from itertools import combinations
for b in range(3):
    d = 2*b+1
    G = symbols("g:"+str(d))
    I = list(combinations(range(d),b))
    A = dict(zip(I,symbols("a:"+str(len(I)))))
    base = sum(g**2 for g in G)*sum(a**2 for a in A.values())
    B = sum(sum(G[i]**2 for i in J)*a**2 for J,a in A.items())
    L = D1 = D2 = 0
    for T in combinations(range(d),b+1):
        c = {i:A[tuple(j for j in T if i!=j)] for i in T}
        L += sum(G[i]*c[i] for i in T)**2
        for i,j in combinations(T,2):
            D1 += (G[i]*c[i]-G[j]*c[j])**2
            D2 += (G[i]*c[j]-G[j]*c[i])**2
    assert factor((b+1)*(base-B)-L-D1) == 0
    assert factor(base+b*B-L-D2) == 0
    assert factor((b+1)**2*base-(2*b+1)*L-b*D1-(b+1)*D2) == 0
print("m=5: both Cauchy deficits and combined bound for b=0,1,2 passed")
