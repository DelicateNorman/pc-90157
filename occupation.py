"""Exact algebra for occupation.md. Run with assertions enabled."""
from sympy import symbols, Rational as Q, factor, diff

h,c,z,x,r,t,q = symbols("h c z x r t q")
m=1+1/h
k=(3-11*h)/2
b=2*k-1+6*h
A=2-8*h-6*h**2
z0=h/(1+h)
F=6*(m-2)*(m-3)/(m*(m-1))
B=F+8*k/m
W=2*(1-z0)
# Bound from the signed moment estimate.
def mom(a):
    return (2+(2*k-4)*t+2*x-2*x*r+
        2*((1+2*a)*(3*t/2-x*r)-(2*a+a*a)*x*(2+r)+a*a*x*(2*m-1-r)))
assert factor(mom(h)-(2+(A-4*(1+h)**2*(r-z0))*x+b*t))==0
assert factor(B-(2+A*W+4*z0*b))==0
assert factor((4*k-B)*(1+h)+10*h*(1-h))==0
assert factor(F/(4-8/m)-3*(1-2*h)/2)==0
assert factor(q/(1-q)-z/(1-z)-(q-z)/(1-z)**2-
              (q-z)**2/((1-z)**2*(1-q)))==0
small=4*z0+2*(c-z0)/(1-z0)*(W-x)+2*x*(r-z0)/(1-z0)**2
gap=(A-2*b*(c-z0)/(1-z0))*(W-x)+10*h*x*(r-z0)/(1-z0)**2
assert factor(B-mom(h).subs(t,small)-gap)==0
assert factor(A-2*b*(Q(4,9)-z0)/(1-z0)-2*(1-6*h-52*h*h)/9)==0
large=4*c-2*x*(c-r)
beta=2*k-1
M=2+4*c*beta+2*(1-beta*c-(2-beta)*c*c)*(1-c)/c
assert factor(mom(0).subs(t,large).subs(r,c*c).subs(x,(1-c)/c)-M)==0
assert factor(diff(M,c,2)-4/c**3-44*h)==0
assert factor((B-M.subs(c,Q(4,9)))*162*(1+h)-(27+151*h-3116*h**2))==0
assert factor((B-M.subs(c,Q(1,2)))*2*(1+h)-h*(9-31*h))==0
for v in [1-6*h-52*h*h,27+151*h-3116*h*h,9-31*h]:
    assert diff(v,h,2)<=0 and min(v.subs(h,w) for w in (0,Q(1,11)))>0
    print(v, "endpoints",v.subs(h,0),v.subs(h,Q(1,11)))
print("Moment identities, two ranges, determinant test and convexity passed.")
