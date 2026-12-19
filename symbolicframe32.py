from sympy import symbols, cancel, factor, Rational as Q, Poly, expand
k,m,x,y,d,h=symbols('k m x y d h')
s=k/(m-k)
p=k*(k-1)/((m-k)*(m-k-1))
q=(m-2*k)*(m-2*k-1)/(2*k*(2*k-1))
assert cancel((1-s)/2-(m-2*k)/(2*k)*p-2*p*q-(m-2*k)*(m-2)/(2*(2*k-1)*(m-k)*(m-k-1)))==0
s=1/(d-1)
X=1-2/d
Y=1-4/d
A=(1-s)/2
C=A/s
def f(a,b,c):
 return a*(1-x*x)+b*(1-y*y)*Q(1,2)+c*(x*x-y)-2*x*(1-y)
def ev(w,t):return factor(w.subs({x:t,y:Y})/(d-2))
assert cancel(f(1-2*s,1,1)-2*(1+s)*(x-1)*(x-X)+(y-2*x+1)**2/2)==0
assert ev(f(A,1,C),X)==0
G=ev(f(A,1,C),X/2)
J=ev(f(2*A,Q(1,2),2*C),0)
L=ev(f(2*A,Q(1,2),2*C),X/2)
assert cancel(G-(1/(2*(d-1))+4/d**2-(d-4)/(2*d))/2+(d-2)/(8*(d-1))*X**2)==0
assert cancel(J-1/(d-1)-2/d**2+(d-4)/d)==0
assert cancel(L+3*(d**2-6*d+4)/(4*d*(d-1)))==0
for t in [G,J,L]:
 n=Poly(cancel(-t*8*d*d*(d-1)).subs(d,h+6),h)
 print('strict coefficients',n.all_coeffs())
 assert all(u>0 for u in n.all_coeffs())
print('General frame identities checked including d=6')
