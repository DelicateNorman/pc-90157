"""Independent controls on the 48-orbital spectral bounds and certificates."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
import json
import sympy as sp
from mean48 import PBOUND,Y,line,steps
from check46 import negative
from checkcross import controls
from verifycross import parse,evaluate


def phase(ks,raw,P):
    # Longest-side boxes on [0,eta]; all three projection tests constrain
    # twice the real part of the product. Use a separate upper for x(T-x)^2.
    upper=[Q(a,1000) for a in raw[1:4]]
    T=Q(6,2-Q(raw[0],1000))-3
    m=sum(ks)
    def bounds(i):
        j,k=ks[i-1],ks[i-2]
        return Q(j*k,(m-j)*(m-k))
    r=[bounds(i) for i in range(3)]
    todo=[([Q(0)]*3,upper)]
    count=0
    while todo:
        l,h=todo.pop()
        count+=1
        if sum(x*x for x in h)<=P:continue
        low,high=-2,2*prod(h)
        for i in range(3):
            a,b,c=l[i],l[i-1],l[i-2]
            z=r[i]*(1-b*b)*(1-c*c)-b*b*c*c
            low=max(low,a*a-max(z,0))
            x=max(a,min(h[i],T/3))
            high=min(high,x*(T-x)**2-a*(b*b+c*c))
        if low>high:continue
        j=max(range(3),key=lambda i:h[i]-l[i])
        assert h[j]-l[j]>Q(1,10**7)
        u=l.copy();v=h.copy()
        u[j]=v[j]=(l[j]+h[j])/2
        todo.extend([(u,h),(l,v)])
    return count


def rational_functions():
    a=sp.Rational(1,3)
    r=sp.Rational(17,19)
    z=sp.Symbol('z')
    x=z+sp.Rational(5,2)
    u=x-a
    g=sp.cancel((a+r*u)/(a+(u-a)**2/(1-a)+r*u*u/a))
    for f in (g,-g.diff(z),g.diff(z,2)):
        p,q=sp.cancel(f).as_numer_denom()
        for v in (p,q):assert all(y>0 for y in sp.Poly(v,z).all_coeffs())
    return Q(g.subs(z,0)),Q(g.subs(z,sp.Rational(77,25)))


def compare_lines():
    g,h=rational_functions()
    for s in range(2,21):
        e=s*g-(g-h if s!=20 else 0)
        for k in range(6,12):
            def c(i):return 1-Q(2*i+2,(25-k+i)*i)
            def B(p,i):
                return sum(prod(c(r) for r in range(i,j))*(1+Q(p-2*j,j)*e)
                           for j in range(i,p//2+1))
            y=[Q(b,10)+Q((s-20)*(b-a),180) for a,b in zip(Y[k-6][:3],Y[k-6][3:])]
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


def run():
    data=json.loads(Path(__file__).with_name('cross48.json').read_text())
    triples=[ks for ks in combinations_with_replacement(range(1,24),3) if sum(ks)==24]
    tests=[ks for ks in triples if 1 not in ks and ks[:2]!=(2,2) and ks!=(8,8,8)]
    assert len(data)==len(tests)
    print('all and tested triples',len(triples),len(tests))
    compare_lines()
    print('checked 114 linear bounds by matrix inversion')
    for ks,p in PBOUND.items():
        raw,cert=data['-'.join(map(str,ks))]
        n=phase(ks,raw,Q(p,1000))
        u=Q(279,50)-Q(1,3)
        assert sum(k*(25-k) for k in ks)+24*(Q(p,1000)-3)<3*u*(9*u-3)/2
        assert min(steps(ks))>Q(89,1000)
        rows=parse(ks,cert)
        for mode in ('missing mean','unknown center'):
            bad=dict(rows)
            if mode=='missing mean':bad.pop(('mean',))
            else:bad['tail',440]=1
            try:evaluate(ks,raw,bad)
            except AssertionError:pass
            else:raise AssertionError(mode)
        print('phase box visits',ks,n,flush=True)
    stats=[]
    for ks in tests:
        controls(ks)
        raw,cert=data.pop('-'.join(map(str,ks)))
        stats.append(negative(ks,raw,cert,ks in PBOUND))
    assert not data
    print('sign or pivot, cubic and final errors:',*[sum(z) for z in zip(*stats)])


if __name__=='__main__':
    run()
