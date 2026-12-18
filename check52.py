"""Independent checks on the 50- and 52-orbital parameters, signs and damaged rows."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import comb,prod
from pathlib import Path
import json
import sympy as sp
from mean52 import PARAM,Y,line,steps
from check46 import negative
from check48 import phase
from checkcross import controls
from verifycross import parse,evaluate


def repeated(eta,P):
    # Reconstruct the two level factors from their binomial definitions.
    def r(k,i):return sp.Rational(comb(k,i),comb(25-k,i))
    w=sp.Symbol('w')
    b=(1-w)*r(7,2)-w*r(7,1)
    v=(1-w)*r(7,2)*r(11,2)+w*r(7,1)*r(11,1)
    q=sp.Poly((1-b)*(1-v)-5*v*(1+b),w)
    assert q.eval(0)>0 and q.count_roots(0,1)==0
    assert b.subs(w,1)>-sp.Rational(1,2)
    assert Q(2,5)+Q(eta**2,10**6)<P
    # A smaller trial parameter really would fail this positivity argument.
    assert ((1-b)*(1-v)*sp.Rational(19,100)-v*(1+b)).subs(w,sp.Rational(4,5))<0


def rational_functions(H,m):
    a=sp.Rational(1,3)
    r=sp.Rational(9,10) if m==25 else sp.Rational(19,21)
    z=sp.Symbol('z')
    threshold=sp.Rational(51,20) if m==25 else sp.Rational(13,5)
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
            y=[Q(b,10)+Q((s-20)*(b-a),180) for a,b in zip(Y[m][k-6][:3],Y[m][k-6][3:])]
            A=sp.diag(*(2*v-1 for v in y))
            A[2,2]-=c(3)*B(2*k,4)
            for i in (1,2):
                A[i,i-1]=-y[i]**2
                A[i-1,i]=-c(i)
            assert all(A[:i,:i].det()>0 for i in (1,2,3))
            w=A.inv()[0,:]
            assert min(w)>0
            v=sp.Matrix([prod(B(2*k-1,j) for j in range(1,i+1))/i for i in (1,2,3)])
            assert (Q(w[0]*y[0]**2),Q(w.dot(v)))==line(k,s,H,m)


def run(m):
    data=json.loads(Path(__file__).with_name(f'cross{2*m}.json').read_text())
    triples=[ks for ks in combinations_with_replacement(range(1,m),3) if sum(ks)==m]
    tests=[ks for ks in triples if 1 not in ks and ks[:2]!=(2,2) and ks!=(8,9,9)]
    assert len(data)==len(tests)
    print('all and tested triples',len(triples),len(tests))
    systems=0
    for ks,(p,h) in PARAM.items():
        if sum(ks)!=m:continue
        H=Q(h,1000)
        compare_lines(ks,H)
        systems+=19*len(set(ks))
        raw,cert=data['-'.join(map(str,ks))]
        if ks==(7,7,11):
            repeated(raw[3],Q(p,1000))
            n='repeated'
        else:n=phase(ks,raw,Q(p,1000))
        u=H-Q(1,3)
        assert sum(k*(m+1-k) for k in ks)+m*(Q(p,1000)-3)<3*u*(9*u-3)/2
        assert min(steps(ks,H))>0
        rows=parse(ks,cert)
        for mode in ('missing mean','unknown center'):
            bad=dict(rows)
            if mode=='missing mean':bad.pop(('mean',))
            else:bad['tail',440]=1
            try:evaluate(ks,raw,bad)
            except AssertionError:pass
            else:raise AssertionError(mode)
        print('phase box visits',ks,n,flush=True)
    print('checked linear systems',systems,flush=True)
    stats=[]
    for ks in tests:
        controls(ks)
        if ks==(6,10,10):
            cert=data['6-10-10'][1]
            assert max(t[1] for t in cert if t[0]=='M')==18
            try:parse(ks,[['M',19,[1]]])
            except AssertionError:pass
            else:raise AssertionError('unsupported projection order')
        raw,cert=data.pop('-'.join(map(str,ks)))
        stats.append(negative(ks,raw,cert,ks in PARAM))
    assert not data
    print('sign or pivot, cubic and final errors:',*[sum(z) for z in zip(*stats)])


if __name__=='__main__':
    for m in (25,26):run(m)
