"""Reconstruct the prefix comparison by backward pivots and secants."""
from math import comb,ceil
from fractions import Fraction as Q
from pathlib import Path
from functools import cache
import json
from replayshortbound32 import upper,D
from replaytwelve28 import R,test_signs
from itertools import product
from replayshortbound32 import cost
N=comb(45,16)

def gram(row):
    assert len(row)==9 and all(type(i) is int for i in row)
    c,k,*p,fee=row
    C=5-c
    assert C in (1,2) and 0<k<20 and min(p[:4])>=0
    y=R(k,20)
    a,b,e,f,x,z=[R(w,10000) for w in p]
    base=R(fee,10**6)-(a+b+e+f)*R(89,400)**2
    count=pivots=0
    for u,v in product(range(33),range(C+1)):
        for r in range((32-u-v)//2+1):
            w=32-u-v-2*r
            if w>2*c:continue
            size=min(C-v,r)+1
            A=40-u
            B=C-v
            pairs=[(r-j,j) for j in range(size)]
            mass=[comb(A,i)*comb(B,j) for i,j in pairs]
            # Compute inner products of the two lowered outputs.
            def drop(i,j):
                out={}
                if i:out[i-1,j]=A-i+1
                if j:out[i,j-1]=y*(B-j+1)
                return out
            lower=[drop(*q) for q in pairs]
            vec=[]
            group=a*(w in {0,2,2*c})+b*(w in {0,2*c-2,2*c})
            for j in reversed(range(size)):
                i,t=pairs[j]
                h=w+v+2*t
                diag=base+x*(h-R(32,9))+z*(w-R(32*c,45))
                if not u:
                    diag+=R(comb(40,i),N)*(e*(h in {0,2,10})+f*(h in {0,8,10}))
                for l in reversed(range(j,size)):
                    val=diag*mass[j] if j==l else R(0)
                    if not (u or v):val+=group*R(mass[j]*mass[l],N)
                    for (s,t0),q in lower[j].items():
                        val-=q*lower[l].get((s,t0),0)*comb(A,s)*comb(B,t0)
                    val*=N*9*16*10**8
                    assert val.denominator==1
                    vec.append(int(val))
            # Convert back to the forward triangle for test_signs, which
            # eliminates in reverse order.
            def at(i,j):return vec[i*(i+1)//2+j]
            test_signs(size,[at(size-1-j,size-1-i) for i in range(size) for j in range(i+1)])
            count+=1;pivots+=size
    return count,pivots


def tangent(m,d):
    # p = u/(1+u); evaluate the numerator of minus the second derivative.
    def terms(p):
        t=1-Q(2,m-15)
        A=t*d
        B=d*d*(1-t)
        C=2*d-1
        return (A*p+(1-A)*p**2-p**3,A+2*(1-A)*p-3*p**2,2*(1-A)-6*p,
                d*A+B*p-C*p*p,B-2*C*p,-2*C)
    vals=[]
    for u in range(6):
        n,a,b,v,c,e=terms(Q(u,u+1))
        vals.append((1+u)**5*(-b*v*v+n*e*v+2*c*(a*v-n*c)))
    # Interpolate degree at most five into the ordinary monomial basis.
    coeff=[Q(0)]*6
    for i,y in enumerate(vals):
        L=[y]
        for j in range(6):
            if i!=j:
                L=[(a-j*b)/(i-j) for a,b in zip([0]+L,L+[0])]
        coeff=[x+y for x,y in zip(coeff,L)]
    assert all(c>0 for c in coeff)
    n,a,_,v,c,_=terms(Q(13,25))
    assert a*v>n*c
    def f(p):
        n,_,_,v,_,_=terms(p)
        assert v>0
        return n/v
    return f



@cache
def envelope(b,A,B,n):
    assert min(A,B)>=0 and 0<b<=11
    v=Q(n,10**6)
    j=45-b
    value=Q(0)
    for k in range(2*b+1):
        for l in range((32-k)//2+1):
            h=32-k-2*l
            if h+l>j:continue
            y=l*(j+1-h-l)-v*(k-Q(32*b,45))
            if not h:
                z=A*(k in (0,2,2*b))+B*(k in (0,2*b-2,2*b))
                y-=Q(z*comb(j,l),N*10**6)
            value=max(value,y)
    return value+(A+B)*Q(89,400)**2/10**6,v*v*2*b*j/45

@cache
def input_data():
    table=json.loads(Path(__file__).with_name('jactivity.json').read_text())
    others=json.loads(Path(__file__).with_name('jointprices.json').read_text())
    assert all(type(i) is int for row in table+others for i in row)
    return table,others

def setup(d,g):
    f=tangent(45,d)
    table,mixed=input_data()
    S=[0]
    for i in range(1,45):
        a=Q(16,45)+upper(g*(45-i)/(90*i))
        cost=f(a) if a<=Q(13,25) else Q(121,500)/(d-1)
        S.append(int(upper(i*i*cost)*D))
    S.append(int(D*upper((435+45*(Q(89,400)**2-Q(5537,10000)))/d)))
    for row in table:
        v,w=envelope(*row)
        k=45-row[0]
        S[k]=min(S[k],int(D*upper(v/d+upper(w*g/d**2))))
    lines=[]
    for c,k,_,_,_,_,s,t,fee in mixed:
        mean=Q(5*s+c*t,45)
        square=40*mean**2+(5-c)*(s-mean)**2+c*(s+t-mean)**2
        z=Q(fee,10**6)+upper(2*g*square)/10000
        lines.append((45-c,20-k,k,int(upper(400*z/d)*D)))
    return S,lines

def profiles(d,g):
    S,F=setup(d,g)
    # Independent rectangular subdivision. q is the 40-pair sum.
    pieces=0
    def visit(l,r):
        nonlocal pieces
        A=S.copy()
        for j,u,v,w in F:A[j]=min(A[j],(w-u*l+v-1)//v)
        A[40]=min(A[40],r)
        for j in range(44,0,-1):A[j]=min(A[j],A[j+1])
        if A[40]<l or cost(A.copy())<1:
            pieces+=1
            return
        def ok(x,y):
            nonlocal pieces
            T=[min(v,r+(j-40)*(x if j<40 else y)) for j,v in enumerate(A)]
            if cost(T)<1:
                pieces+=1
                return True
            if y-x<=max(2,(r-l)//10):return False
            h=(x+y)//2
            return ok(x,h) and ok(h,y)
        old=pieces
        if ok(0,(r+39)//40):return
        pieces=old
        assert r-l>20,(l,r)
        a,b=(2*l+r)//3,(l+2*r)//3
        visit(l,a);visit(a,b);visit(b,r)
    # Ceiling for x is rounded up in every interval.
    visit(0,S[40])
    return pieces
