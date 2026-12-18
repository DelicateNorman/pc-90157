"""Independent checks: string coordinates, projection, symbolic interval tests."""
from math import comb as C, factorial as fact
import sympy as s
from verifybalanced72 import solve, systems, cases, bands, cols, recursion

Q=s.Rational
a=Q(1,3)
p,N=24,72
n,t=C(N,2),C(p,2)
u,x,v,b = s.symbols("u x v b")
phi = u**2/(u+a)
eta = u/(u+a)
G = (a+Q(23,25)*u)/((u-a)**2/(2*a)+a+Q(23,25)*u*u/a)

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
    for L,h in set([(Q(L,1000),Q(h,1000)) for _,_,L,h,*_ in bands[1:]]):
        val=(phi-poly(L-x,h)).subs(u,x)
        positive(-s.cancel(val.subs(x,L+a-1/v)).diff(v,2),v,1/(L/2+a))
        positive(((u-h)**2/(u+a)).diff(u),u,2)
        positive((u-h).diff(u)/(u+a)-(u-h)/(u+a)**2,u,2)
    debt=(u-Q(21,5))*(u-Q(51,500))**2
    for j in (1,2):positive(debt.diff(u,j),u,Q(21,5))
    c=(t-u)/(1128-u-a)
    assert s.factor((phi+(t-u)*c).diff(u)-(eta-c)*(2-eta-c))==0
    print("interpolation, convexity, monotone square loss checked")

def rec(entry):
    D,H,L,e=entry
    e=Q(e,100000)
    def c(d,j):
        sym=Q(fact(j)*fact(D-1),fact(D+j))
        norm=1/s.binomial(D+j,j+1)
        assert norm/sym==j+1
        return 1-2*norm/(sym*(36-(d+1)//2+j+1)*j)
    def cap(d,j):
        y,w=0,1
        for i in range(j,d//2+1):
            y+=w*(1+e*(d-2*i)/i)
            w*=c(d,i)
        return y
    Z=[s.S.One,Q(L,1000)]
    loss=2*D*a
    for j in range(1,7):
        loss*=cap(23,j)
        Z.append((Z[j]**2/Z[j-1]-Z[j]-loss/j)/c(24,j))
    assert min(Z)>0 and Z[-1]>Z[-2]*cap(24,7)
    assert [z/w for z,w in zip(Z[1:],Z)]+[cap(24,7)]==recursion(entry)

def identities():
    def vec(fn):return s.Matrix([fn(j) for j in range(0,p+1,2)])
    q=[vec(lambda j:sum((-1)**l*C(p-j,l)**2*C(j,i-l) for l in range(i+1)))
       for i in range(p+1)]
    assert s.Matrix.hstack(*q[:13]).det()!=0
    e=q[0]
    assert all(q[i]==q[24-i] for i in range(13))
    def proj(i):
        return sum(((-1)**l*Q(C(p-i+l,l)**2,C(N-2*i+l+1,l))*q[i-l]
                    for l in range(i+1)),s.zeros(13,1))
    F,S=[vec(lambda j:C(p-j,p-i)*C(2*p-j-i,p-i)) for i in (0,2)]
    f=Q(fact(24)**3,fact(12)**3*fact(36))
    J=Q(3*t*t,3*t+n)
    bound=(S-J*(F-f*e))/f
    def total(b,h):
        A,B,D=s.Poly(poly(b,h),u).all_coeffs()
        return A*q[2]+(B*t+D*n)*e
    def diff(b,h,y):
        return (phi-poly(b,h)).subs(u,y)
    data={'F':F-f*e}
    for i in range(25):
        data['m'+str(i)]=proj(i)
        if i%2==0:
            data['Z'+str(i)]=vec(lambda j:C(2*p-2*j,p-j)*int(j==i))
    tests=systems()
    def compare(i,code,target):
        M=s.Matrix.hstack(e,*[data[name] for name in cols[int(code)].split()],q[1]-p*a*e)
        w=M.inv()*target
        assert M*w==target and min(w[:-1])>0
        assert w[:-1]==solve(tests[i])
    assert bands[0][0]==0 and bands[-1][1]==7714
    idx=0
    for i,(lo,hi,L,h,initial,parts,mx,rcodes) in enumerate(bands):
        if i:assert bands[i-1][1]==lo
        assert any(D==2 and y>=hi and cap==L for D,y,cap,_ in cases)
        lo,hi,L,h,mx=[Q(k,1000) for k in (lo,hi,L,h,mx)]
        flat=(t-lo)/(n-1)
        loss=bound-(phi.subs(u,lo)+(n-1)*phi.subs(u,flat))*e
        W=q[2]+(n*h*h-2*h*t)*e
        if i:W-=(lo-h)**2*e
        b=L-hi if i else Q(21,5)
        def sec(j):
            return (eta.subs(u,j)-eta.subs(u,h))/(j-h)
        d1=sec(b)
        d0=sec(hi) if i else d1
        g=G.subs(u,b)
        T=G.subs(u,lo)*((hi-h)**4*d0**2*e+(hi-h)**2*(d0**2+d1**2)*W) if i else s.zeros(13,1)
        # Bound G on the overlap of the chords by clearing a square.
        delta0=b-u
        boundg=g+delta0/(2*b**2)+delta0**2/(b-a)**2
        numerator,den=s.cancel((boundg-G)/delta0).as_numer_denom()
        assert den.subs(u,b)>0
        for part in (numerator,den):
            assert min(s.Poly(s.cancel((1+v)**3*part.subs(u,(a+v*b)/(1+v))),v).all_coeffs())>=0
        beta=3*(Q(1,2)+eta.subs(u,h)-h*d1)
        for side,y in enumerate((lo,hi) if i else (hi,)):
            if i:
                R=bound-total(L-y,h)-diff(L-y,h,y)*e
            else:
                assert b*3000>=cases[-1][2] and b<L-hi<=hi
                line=eta.subs(u,h)+d1*(u-h)
                err=poly(b,h)-2*u*line+(u+a)*line**2
                assert s.cancel(err-d1**2*(u-h)**2*(u-b))==0
                R=bound-total(b,h)+sum(err.subs(u,j) for j in (hi,L-hi))*e
            data['R']=R
            compare(idx,rcodes[side],mx*e-R)
            compare(idx+1,initial[side],parts[-1][0]*e-W)
            idx+=2
            low=0
            for w,delta,prop,z,*codes in parts:
                data['lo']=W-low*e
                if prop:
                    assert lo>=6 and prop>0 and z>0
                    data['z']=(4*data['Z4']+data['Z6'])/(4*f)+Q(prop,100)*loss-Q(z,1000)*e
                K=Q(23,34)**2*450/delta
                small=sec(L-lo) if i else d1
                cap=w/(2*b**2)+mx/((b-a)*small)**2
                cost=max(11/d0,K*min(w*(1-g)/(b-Q(1,2)),cap))
                delta=Q(delta,100)
                goal=(beta-delta-137/(4*cost))*data['m3']-cost*R-K*(T+w*g*d1**2*W)
                compare(idx,codes[side],goal)
                idx+=1
                low=w
    assert idx==len(tests)==1179
    print("1179 independent systems agree; 14148/14148 coefficients")

def mixed():
    def row(r):
        return s.Matrix([[sum((-1)**l*C(p-j,l)*C(p+1-j,l)*C(j,r-l)
                              for l in range(r+1)) for j in range(p+1)]])
    M=s.Matrix.vstack(*map(row,[0,1,3,7,20,21,23,24]))
    v=[4,6,10,12,15,17,22,24]
    w=row(22)[:,v]*M[:,v].inv()
    assert max(w[2:-1])<0<w[-1] and w[0]+w[1]*25/3+w[-1]<1023
    gap=w*M-row(22)
    assert min(gap)==0 and [j for j,z in enumerate(gap) if not z]==v
    assert min(gap-M[0,:]/10**12)<0
    print("mixed coefficients recovered",w)

if __name__=="__main__":
    scalar()
    mixed()
    for entry in cases:rec(entry)
    print("ten direct product recursions agree")
    identities()
