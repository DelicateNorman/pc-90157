"""Independent checks on the 54-orbital parameters, signs and damaged rows."""
from fractions import Fraction as Q
from math import comb,prod
from pathlib import Path
import json
import sympy as sp
from variance54 import H,xi,Y,line,steps
from check46 import negative
from replaycross import run as reconstruct
from checkcross import controls
from verifycross import parse,evaluate


def inverse_bound(H):
    x=sp.Symbol('x')
    a=sp.Rational(1,3);h=sp.Rational(87,200);t=sp.Rational(53,20)
    budget=(x-a)**2/x
    charge=x-2*a+(a/h)**2*(2*h-x+(x-h)**2/t)
    c=(a/h)**2*(H-h)**2/(H*t)
    assert sp.cancel(budget-charge-(a/h)**2*(t-x)*(x-h)**2/(x*t))==0
    assert sp.cancel(budget-charge+c*(x-t)-(a/h)**2*(x-t)*(H-x)*(H*x-h**2)/(H*x*t))==0
    assert a<h<t<H and H*t>h**2
    assert (budget-charge).subs(x,H)<0
    assert (budget-charge+c*(x-t)).subs(x,H)==0


def rational_functions(H,m):
    a=sp.Rational(1,3)
    r=1-sp.Rational(2,m-4)
    z=sp.Symbol('z')
    threshold=sp.Rational(53,20)
    x=z+threshold
    u=x-a
    g=sp.cancel((a+r*u)/(a+(u-a)**2/(1-a)+r*u*u/a))
    for f in (g,-g.diff(z),g.diff(z,2)):
        p,q=sp.cancel(f).as_numer_denom()
        for v in (p,q):assert all(y>0 for y in sp.Poly(v,z).all_coeffs())
    return Q(g.subs(z,0)),Q(g.subs(z,H-threshold))


def compare_lines(ks,H):
    m=sum(ks)
    g,h=rational_functions(H,m)
    for s in range(2,21):
        e=s*g-(g-h if s!=20 else 0)
        for k in set(ks):
            def c(i):return 1-Q(2*i+2,(m-k+i+1)*i)
            def B(p,i):
                return sum(prod(c(r) for r in range(i,j))*(1+Q(p-2*j,j)*e)
                           for j in range(i,p//2+1))
            y=[Q(b,10)+Q((s-20)*(b-a),180) for a,b in zip(Y[k][:3],Y[k][3:])]
            A=sp.diag(*(2*v-1 for v in y))
            A[2,2]-=c(3)*B(2*k,4)
            for i in (1,2):
                A[i,i-1]=-y[i]**2
                A[i-1,i]=-c(i)
            assert all(A[:i,:i].det()>0 for i in (1,2,3))
            w=A.inv()[0,:]
            assert min(w)>0
            v=sp.Matrix([prod(B(2*k-1,j) for j in range(1,i+1))/i for i in (1,2,3)])
            assert (Q(w[0]*y[0]**2),Q(w.dot(v)))==line(k,s)


def repeated():
    R=sp.Rational
    w,x,z=sp.symbols('w x z')
    p=R(1,12)
    def level(k,j):return R(comb(k,j),comb(27-k,j))
    a=[level(11,j) for j in range(1,12)]
    c=[level(5,j)*a[j-1] for j in range(1,6)]
    for v in (a,c):assert all(i>j>0 for i,j in zip(v,v[1:]))
    b=(1-w)*a[1]-w*a[0]
    V=(1-w)*c[1]+w*c[0]
    gap=p*(1-b)*(1-V)-V*(1+b)
    assert sp.Poly(gap,w).count_roots(-sp.oo,sp.oo)==0 and gap.subs(w,0)>0
    print('gap:',sp.factor(gap),'discriminant:',sp.discriminant(gap,w))
    assert 3*p>(1-p)*c[0]
    # A lower threshold without further changes would be unsafe.
    assert (R(1,13)*(1-b)*(1-V)-V*(1+b)).subs(w,R(3,10))<0
    d=(z-x)**2/(z-x*x)
    assert sp.cancel(d.diff(x)-2*z*(x-1)*(z-x)/(z-x*x)**2)==0
    assert sp.cancel((d-3).subs(x,-R(1,2))-(z-1)**2/(z-R(1,4)))==0
    assert sp.cancel(d.diff(z)-(z-x)*(z+x-2*x*x)/(z-x*x)**2)==0
    assert sp.expand(1+x-2*x*x-(1-x)*(1+2*x))==0
    assert sp.cancel(d.subs(z,1)-(1-x)/(1+x))==0
    assert 2*p+(p+(1-p)*a[0])**2==R(24913,36864)<R(17,25)
    print('repeated and mixed factors:',a[:2],c[:2])


def variance():
    R=sp.Rational
    ks=(5,11,11)
    assert H==R(241,40) and xi==R(53,20)
    Z=sum(k*(28-k)-27 for k in ks)+27*R(17,25)
    assert Z<75*(H-R(1,3))
    cap=R(41,200)
    assert rational_functions(H,27)[1]<cap**2
    # Conditional means at Y and two X slots, holding their sum fixed.
    S,t,b=sp.symbols('S t b')
    m=(S-t)/2
    means=[t,m+b,m-b]
    v=sum((x-S/3)**2 for x in means)/3
    assert sp.expand(v-(t-S/3)**2/2-2*b*b/3)==0
    y=5*cap
    f=R(2,3)+2*S*S/9
    assert f.subs(S,5)>H and f.subs(S,3*y)<H
    g=f-(S/3-y)**2/2
    assert min(sp.Poly(g.diff(S),S).all_coeffs())>0
    assert g.subs(S,5)==R(57757,9600)<H
    print('Z, cap at S=5, slack:',Z,g.subs(S,5),H-g.subs(S,5))


def destinations(cert):
    ds=[10,22,22]
    out=set()
    for op,*args,_ in cert:
        if op=='P':
            b,r=args
            d=(b,r,54-b-r)
        elif op in ('move','tr'):
            if op=='move':
                b,a=args
                r=2
            else:a,b,r,_=args
            d=(a-r,b+r,54-a-b)
        else:continue
        assert set(ds)&set(d) and min(d)>=0
        out.add(tuple(sorted(t//2 for t in d)))
    assert (8,9,10) not in out
    print('destinations:',sorted(out))


def run():
    ks=(5,11,11)
    raw,cert=json.loads(Path(__file__).with_name('variance54.json').read_text())
    repeated()
    variance()
    compare_lines(ks,H)
    assert min(steps())>0
    inverse_bound(sp.Rational(H))
    print('38 systems, direction and reciprocal polynomials checked')
    destinations(cert)
    controls(ks)
    from replaycross import trial
    assert trial(10,22,22)==Q(81536,345)
    assert (comb(32,10),comb(44,22))==(64512240,2104098963720)
    print('new list:',reconstruct(ks,raw,cert))
    old=json.loads(Path(__file__).with_name('cross54.json').read_text())['5-11-11']
    print('prior list:',reconstruct(ks,*old))
    rows=parse(ks,cert)
    for mode in ('missing mean','unknown center','bad inverse center','bad order'):
        bad=dict(rows)
        if mode=='missing mean':bad.pop(('mean',))
        elif mode=='unknown center':bad['tail',440]=1
        elif mode=='bad inverse center':bad['res',430]=1
        else:bad['P',22,12]=bad['P',22,4]
        try:evaluate(ks,raw,bad)
        except AssertionError:pass
        else:raise AssertionError(mode)
    print('four row errors; signs or pivots, cubic and final errors:',*negative(ks,raw,cert,True))


if __name__=='__main__':
    run()
