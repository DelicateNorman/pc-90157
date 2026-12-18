"""Independent signs, polarized contraction controls, and damaged rows."""
from itertools import permutations
from pathlib import Path
from fractions import Fraction as Q
from math import comb, factorial, prod
from random import Random
import json
from sympy import symbols, Poly, Rational as R, cancel, discriminant
from integer import wedge, adjoint, norm, sgn, scale, conj
from verifycross import verify, cases, parse, evaluate, setup
from checkcross import controls


def direct(a,N):
    # Inputs have disjoint components as well as single-index exchanges.
    rng=Random(1000*a+N)
    X={((1<<a)-1)<<(a*i):v for i,v in enumerate(((1,2),(1,-3),(4,5)))}
    for _ in range(15):
        u=sum(1<<i for i in rng.sample(range(N),a))
        X[u]=rng.randrange(-5,6),rng.randrange(-5,6)
    Z=wedge(X,X)
    triple=wedge(X,Z)
    f=(1<<N)-1
    Y={u^f:scale(conj(z),sgn(u,u^f)) for u,z in Z.items()}
    assert norm(triple)>0 and norm(Y)==norm(Z)
    assert norm(adjoint(X,Y))==norm(triple)
    t=0
    for j in range(N):
        g={1<<j:(1,0)}
        U=adjoint(g,X)
        L=wedge(U,Z)
        assert adjoint(g,triple)=={i:scale(w,3) for i,w in L.items()}
        s=norm(adjoint(U,Y))
        assert s==norm(L)
        t+=s
    assert 3*t==a*norm(triple) and 2*t!=a*norm(triple)
    print('cube',a,N,norm(triple),t)


def algebra():
    z,d,w,t=symbols('z d w t')
    b=(1-w)*R(42,240)-w*R(7,16)
    v=(1-w)*R(21*36,120*91)+w*R(63,16*14)
    gap=R(9,50)*(1-b)*(1-v)-v*(1+b)
    assert gap.subs(w,0)>0 and discriminant(gap,w)<0
    Z=105+23*R(9,50)
    assert R(661,125)>8*Z/(Z+56)
    tau=R(3,4)
    # Clear the eigenvector comparison and prove positivity without the
    # Taylor lower bound used in the primary verifier.
    expr=R(11,100)*(z+(d-z)**2/(1-z)+tau*d**2/z)-(z+tau*d)
    coeffs=Poly(cancel(expr.subs(d,3+t)*z*(1-z)),t).all_coeffs()
    for p in coeffs:
        assert p.subs(z,0)>0 and Poly(p,z).count_roots(0,1)==0
    print('coordinate polynomial checked by real-root count')
    def c(i):
        return 1-R(2*i+2,i*(17+i))
    for D in (2,4):
        def B(p,i):
            return sum(prod(c(r) for r in range(i,j))*(1+R((p-2*j)*D*11,100*j))
                       for j in range(i,p//2+1))
        y1=t+4+D
        y2=cancel((y1-1-t*B(13,1)/y1)/c(1))
        y3=cancel((y2-1-t*B(13,1)*B(13,2)/(2*y1*y2))/c(2))
        for expr in (y2,y3-B(14,3)):
            for p in expr.as_numer_denom():
                assert p.subs(t,0)>0 and Poly(p,t).count_roots(0,2*D)==0
        print('whole interval verified',D,2*D)
    def loss(x):return (x-R(47,100))**2*(x-3)
    assert loss(z).diff(z,2).subs(z,3)>0 and loss(z).diff(z,3)>0
    for H in (R(661,125),R(1337,250)):
        assert max(3*loss(4),loss(5))<loss(H)
    assert 3*loss(4)>loss(R(24,5))


def negative(ks,raw,cert,extra):
    base=parse(ks,cert)
    signs=0
    for term in cert:
        if term[0] in ('one','f','zero'):continue
        w=term[-1]
        bad=term[:-1]+[[-1]+w[1:] if isinstance(w,list) else -1]
        try:parse(ks,[bad])
        except AssertionError:signs+=1
        else:raise AssertionError(term[0])
    _,slots,_,_,cubes=setup(ks)
    n=len(slots)
    for i,j,k in cubes:
        Z=base['pos',slots[i-1],2] if i<=n else base['us',slots[i-n-1]]
        a=1 if i<=n else sum(ks)+1-slots[i-n-1]//2
        Z[j][k]+=1
        if j!=k:Z[k][j]+=1
        assert evaluate(ks,raw,base,cube=(i,j,k))==a*(1 if j==k else 2)
        Z[j][k]-=1
        if j!=k:Z[k][j]-=1
    if extra:
        bad=[t.copy() for t in cert]
        next(t for t in bad if t[0]=='one')[-1]+=10**48
        try:verify(ks,raw,bad)
        except AssertionError as exc:assert exc.args and exc.args[0]>0
        else:raise AssertionError('invalid final bound')
    return signs,len(cubes),int(extra)

if __name__=='__main__':
    algebra()
    for a,N in [(4,14),(6,20),(14,44),(14,46)]:direct(a,N)
    data=json.loads(Path(__file__).with_name('cross46.json').read_text())
    nums=[]
    for m in (22,23):
        for ks in cases(m):
            controls(ks)
            if ks==(7,8,8):continue
            raw,cert=data['-'.join(map(str,ks))]
            nums.append(negative(ks,raw,cert,ks in [(7,7,8),(7,7,9),(6,7,10)]))
        print('paired controls',2*m,len(cases(m)),flush=True)
    print('Rejected signs or pivots, cubic and final errors:',*[sum(s) for s in zip(*nums)])
