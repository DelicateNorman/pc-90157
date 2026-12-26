"""Second check using Bernstein coefficients and the self transfer formula."""
from fractions import Fraction as R
from math import comb as C
from replaydisk56 import Poly,control,certify

def odd(N):
    v=[(1,11172519715,2924333247),(4,2913401361,20599076960),
       (5,286206135,26778800048)] if N==17 else [(1,97,6)]
    mx=0
    for j in range(1,N+1,2):
        def tr(k):
            return sum((-1)**l*C(j,k-l)*C(N-j,l)**2 for l in range(k+1))
        def prim(k):
            return sum((-1)**l*tr(k-l)*R(C(N-k+l,l)**2,C(59-2*k+l,l))for l in range(k+1))
        mx=max(mx,tr(3)+sum(R(a,b)*prim(i)for i,a,b in v))
    return mx

def verify(i,perturb=0):
    p=16+2*i
    k=6+R(2*i,5);h=R(4+i,50)
    V=R([396,445][i],10)
    r=62+9*i
    l=R([431,538][i],100)
    q=800+130*i
    g=[355,440][i]
    a,b,c=[R(t,10000)for t in [(647,82,83),(615,90,72)][i]]
    a+=R(perturb,10000)
    s=R(21,20);w=R(113,100)
    X=Poly({(1,0):R(1)});Y=Poly({(0,1):R(1)})
    def rect(left,right,linear):
        v=left+X*(right-left)
        u=s+Y*(v-s)
        def D(x):return (x-h)*(x-h)
        def E(x):return (s-2*h)*x+h*h
        def product(f):return f(u)*f(v)
        line=a+b*((k-u)+(k-v))+c*(k-u)*(k-v)
        den=4*(v-R(22,25)) if linear else 1
        return certify(control((line*product(D)-R(l,2*V)*(D(v)*E(u)+D(u)*E(v)))*den-product(D)+product(E)))
    def single():
        v=w+X*(k-w);t=Y
        tau=R(20-i,22-i)
        denom=tau*v*v+t*(1-tau)*v*v-(2*v-1)*t*t
        gap=denom-4*(v-R(22,25))*(t+tau*v)*t*(1-t)
        return certify(control(denom)),certify(control(gap))
    z=odd(p+1)
    m=203+61*i
    assert z*(V+h*p*(p-1)-C(58,2)*h*h)<m*m
    d=(p-1)*(s-2*h)
    assert (57*h*h+d*R(p,58))*50<47*l and 625*d*d<141*q
    bound=2*(a*V*V+2*b*r*V+c*r*r)
    assert bound<g and 2*a*V>=l
    rate=R([140,122][i],1000);weight=68+6*i
    alpha=R(235+2*i,1000)
    assert 4*rate*weight>=54-p
    assert 4*weight*(R(475+6*i,1000)+3*alpha-R(925,1000))>54-p+R(6*m,55-p)
    e1=(rate*(56-p))**2*R(25,38*18**2)
    e2=(3*rate*R(2970-(p-1)*(p-2),2970))**2*V*R(50,9)
    assert e1*g<R(227-34*i,10) and e1*q+e2<85-17*i
    return p,z,single(),rect(s,w,False),rect(w,k,True),bound

def check():return [verify(i) for i in (0,1)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
