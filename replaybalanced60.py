"""Independent checks: string coordinates, projection, symbolic interval tests."""
from math import comb as C, factorial as fact
import sympy as s
from verifybalanced60 import solve, systems, cases, bands, cols, recursion

Q=s.Rational
a=Q(1,3)
p,N=20,60
n,t=C(N,2),C(p,2)
u,x,v,b = s.symbols("u x v b")
phi = u**2/(u+a)
eta = u/(u+a)
G = 2*(3*u+1)/(3*(9*u**2-2*u+1))

def positive(expr,t,v):
    num,den = s.cancel(expr).as_numer_denom()
    for z in (num,den):
        q = s.Poly(z.subs(t,t+v),t)
        assert min(q.all_coeffs())>=0 and q.TC()>0

def poly(t,h):
    line=phi.subs(u,h)+(u-h)*phi.diff(u).subs(u,h)
    return s.cancel(line+(u-h)**2*(phi-line).subs(u,t)/(t-h)**2)

def scalar():
    positive(-G.diff(u),u,Q(1,2))
    positive(G.diff(u,2),u,Q(1,2))
    for L,h in [(Q(879,100),Q(1,10)),(Q(179,20),Q(13,125))]:
        val=(phi-poly(L-x,h)).subs(u,x)
        positive(-s.cancel(val.subs(x,L+a-1/v)).diff(v,2),v,1/(L/2+a))
        positive(((u-h)**2/(u+a)).diff(u),u,2)
        positive((u-h).diff(u)/(u+a)-(u-h)/(u+a)**2,u,2)
    positive(((u-Q(17,5))*(u-Q(1,10))**2/(u+a)).diff(u,2),u,Q(17,5))
    c=(t-u)/(780-u-a)
    assert s.factor((phi+(t-u)*c).diff(u)-(eta-c)*(2-eta-c))==0
    print("interpolation, convexity, monotone square loss checked")

def rec(entry):
    D,H,L,e=entry
    e=Q(e,100000)
    def c(d,j):
        sym=Q(fact(j)*fact(D-1),fact(D+j))
        norm=1/s.binomial(D+j,j+1)
        assert norm/sym==j+1
        return 1-2*norm/(sym*(30-(d+1)//2+j+1)*j)
    def cap(d,j):
        y,w=0,1
        for i in range(j,d//2+1):
            y+=w*(1+e*(d-2*i)/i)
            w*=c(d,i)
        return y
    Z=[s.S.One,Q(L,1000)]
    loss=2*D*a
    for j in range(1,7):
        loss*=cap(19,j)
        Z.append((Z[j]**2/Z[j-1]-Z[j]-loss/j)/c(20,j))
    assert min(Z)>0 and Z[-1]>Z[-2]*cap(20,7)
    assert [z/w for z,w in zip(Z[1:],Z)]+[cap(20,7)]==recursion(entry)

def square(lo,hi,z):
    # Different precision and full quartic, without dropping high powers.
    if not z:return
    def root(y):
        k=10**10
        upper=Q(s.ceiling(s.sqrt(y)*k),k)
        assert upper**2>=y>(upper-Q(1,k))**2
        return upper
    e=G.subs(u,lo)
    w=root(e*(e-Q(1,30)))
    c=lambda t:(190-t)/(780-a-t)
    d=hi/(hi+a)-c(hi)
    m0=Q(17,70)
    sig=Q(C(20,4),C(40,4))-6*m0*Q(190,780)
    r=lo*(lo-a-2*e)-(20*e-2*a)**2/2
    D=sig+6*m0*c(lo)+2*m0*d*Q(29,30)
    H=Q(38,5)
    y=root((hi+a)*H)
    # For fixed q use y as an upper bound in both signed terms.
    P=r/y*(1+x*x/(2*H))-D*y*(1-x*x/(2*H))-2*m0*d*w*root(hi+a)*x
    T=Q(29,15)+4*m0**2/Q(12,25)*((Q(29,30)*x+w*root(H))**2+276*e**2)
    for expr in (P,P**2-z*T):
        v=s.Poly(expr,x)
        assert v.eval(0)>0 and not v.count_roots(0,3)

def identities():
    def vec(fn):return s.Matrix([fn(j) for j in range(0,p+1,2)])
    q=[vec(lambda j:sum((-1)**l*C(p-j,l)**2*C(j,i-l) for l in range(i+1)))
       for i in range(p+1)]
    assert s.Matrix.hstack(*q[:11]).det()!=0
    e=q[0]
    assert all(q[i]==q[20-i] for i in range(11))
    def proj(i):
        return sum(((-1)**l*Q(C(p-i+l,l)**2,C(N-2*i+l+1,l))*q[i-l]
                    for l in range(i+1)),s.zeros(11,1))
    F,S=[vec(lambda j:C(p-j,p-i)*C(2*p-j-i,p-i)) for i in (0,2)]
    f=Q(fact(20)**3,fact(10)**3*fact(30))
    J=Q(3*t*t,3*t+n)
    bound=(S-J*(F-f*e))/f
    def total(b,h):
        A,B,D=s.Poly(poly(b,h),u).all_coeffs()
        return A*q[2]+(B*t+D*n)*e
    def diff(b,h,y):
        return (phi-poly(b,h)).subs(u,y)
    data={'F':F-f*e}
    for i in range(21):
        data['m'+str(i)]=proj(i)
        if i%2==0:
            data['Z'+str(i)]=vec(lambda j:C(2*p-2*j,p-j)*int(j==i))
    tests=systems()
    def compare(i,code,target):
        M=s.Matrix.hstack(e,*[data[name] for name in cols[int(code)].split()],q[1]-p*a*e)
        w=M.inv()*target
        assert M*w==target and min(w[:-1])>0
        assert w[:-1]==solve(tests[i])
    low=total(Q(17,5),Q(1,10))
    for y in [Q(19,4),Q(39,10),Q(353,100)]:
        low+=diff(Q(17,5),Q(1,10),y)*e
    compare(0,0,low-bound)
    assert bands[0][0]==4750 and bands[-1][1]==6552
    for i,(lo,hi,w,z,codes) in enumerate(bands):
        if i:assert bands[i-1][1]==lo
        lo,hi,z=Q(lo,1000),Q(hi,1000),Q(z,1000)
        square(lo,hi,z)
        L,h,delta=(Q(879,100),Q(1,10),Q(11,20)) if i<2 else (
                    Q(179,20),Q(13,125),Q(2,5))
        W=q[2]+(n*h*h-2*h*t-(lo-h)**2)*e
        if z:
            flat=(t-lo)/(n-1)
            loss=bound-(phi.subs(u,lo)+(n-1)*phi.subs(u,flat))*e
            data['z']=data['Z4']/f+Q(12,25)*loss-z*e
        b=L-hi
        d0,d1=[(eta.subs(u,j)-eta.subs(u,h))/(j-h) for j in (hi,b)]
        g=G.subs(u,b)
        C0=G.subs(u,lo)*((hi-h)**4*d0**2*e+(hi-h)**2*(d0**2+d1**2)*W)
        C1=w*d1*d1*g*W
        K=Q(19,28)**2*Q(9,2)/delta
        cost=max(Q(37,2)/d0,w*K*(1-g)/(b-Q(1,2)))
        beta=3*(Q(1,2)+eta.subs(u,h)-h*d1)
        for side,y in enumerate((lo,hi)):
            R=bound-total(L-y,h)-diff(L-y,h,y)*e
            data['r']=R
            j=4*i+1+2*side
            compare(j,codes[side*2],w*e-W)
            compare(j+1,codes[side*2+1],(beta-delta)*proj(3)-cost*R-K*(C0+C1))
    print("33 independent systems agree, 330/330 coefficients; six quartic checks")
if __name__=="__main__":
    scalar()
    for entry in cases:rec(entry)
    print("five direct product recursions agree")
    identities()
