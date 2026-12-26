"""Rational constants for the two unequal-degree lifts in dimension 58."""
from fractions import Fraction as Q
from math import comb as C

def purity(d):
    # Recover each extremal self trace sequence by transfer inversion.
    coeff={17:(40747425517038240,155676995907232800,5763054586819959,435499841200050),
           19:(348,5626,0,0)}[d]
    bound=0
    for j in range(1,d+1,2):
        b=[];m=[]
        for r in range(6):
            y=C(d-j,r)*C(d-j+r,r)
            b.append((-1)**r*(y-sum((-1)**i*C(d-i,r-i)*b[i] for i in range(r))))
            m.append(b[r]-sum(Q(C(d-i,r-i)**2,C(58-2*i,r-i))*m[i] for i in range(r)))
        z=b[3]+sum(Q(a,coeff[0])*m[r] for a,r in zip(coeff[1:],(1,4,5),strict=True))
        bound=max(bound,z)
    assert bound<({17:842,19:1176}[d])
    return bound

def settings(p):
    return [Q(x) for x in {
        16:('.08','6','39.6','62','4.31','800','.0647','.0082','.0083','355','203','.235','.14','68','.475','22.7','85'),
        18:('.1','6.4','44.5','71','5.38','930','.0615','.009','.0072','440','264','.237','.122','74','.481','19.3','68')
    }[p]]

def mode(p,k):
    # 4(y-.88) times the occupation numerator is no larger than the denominator.
    # Use a rational lower estimate on each rectangular box in y and t.
    tau=1-Q(2,30-p//2)
    todo=[(Q('1.13'),k,Q(0),Q(1),0)]
    count=depth=0
    while todo:
        lo,hi,u,v,d=todo.pop()
        assert d<30
        count+=1;depth=max(d,depth)
        r=min(v,max(u,Q(1,2)))
        if lo**2*(tau+(1-tau)*u)-(2*hi-1)*v**2>=4*(hi-Q('.88'))*(v+tau*hi)*r*(1-r):continue
        mid=(lo+hi)/2;b=(u+v)/2
        for x,y in ((lo,mid),(mid,hi)):
            for z,w in ((u,b),(b,v)):todo.append((x,y,z,w,d+1))
    return count,depth

def estimate(p):
    h,k,V,R,L,M,a,b,c,S,m,x,y,e,hcost,fixed,var=settings(p)
    s=Q('1.05')
    assert 2*h<s<k and a*2*V>=L
    D=(s-2*h)*(p-1)
    assert (57*h*h+D*p/58)<=L*Q('.94') and D**2<=M*4*Q('.06')*Q('.94')
    def z(u):return u*(u-s)/(u-h)**2
    def G(v):return Q(1,4)/max(Q('.25'),v-Q('.88'))
    def upper(u,v):return a+b*(2*k-u-v)+c*(k-u)*(k-v)
    todo=[(s,k,s,k,0)]
    count=depth=0
    while todo:
        u,v,r,t,d=todo.pop()
        if u>t:continue
        assert d<30
        count+=1;depth=max(depth,d)
        v=min(v,t);r=max(u,r)
        if upper(v,t)>=G(r)*(1-(1-z(v))*(1-z(t)))+L*(2-z(u)-z(r))/(2*V):continue
        mid=(u+v)/2;cut=(r+t)/2
        for l,j in ((u,mid),(mid,v)):
            for w,i in ((r,cut),(cut,t)):todo.append((l,j,w,i,d+1))
    assert upper(s,s)>=L/V and 2*(a*V**2+2*b*V*R+c*R**2)<S
    q=V+2*h*C(p,2)-1653*h*h
    assert q*purity(p+1)<m*m
    l=54-p
    for j in range(4):
        assert (3-j)*(56-p-j)<=l+Q(2,l+1)*C(3-j,2)*C(57-p-j,2)
    assert l<=4*e*y
    assert Q(1,2)-3*x+Q('0.38')+Q('.045')+(l+6*m/(l+1))/(4*e)<=hcost
    A=(3*y*(1-Q(p-2,54)))**2/Q('1.52')
    B=(3*y*(1-Q((p-1)*(p-2),54*55)))**2*V/Q('.18')
    assert A*S<=fixed and A*M+B<=var
    return p,mode(p,k),(count,depth),purity(p+1),A*S,A*M+B

def check():
    return [estimate(p)for p in (16,18)]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    print(check())
