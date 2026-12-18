"""Independent checks on the 54-orbital parameters, signs and damaged rows."""
from fractions import Fraction as Q
from math import comb,prod
from pathlib import Path
import json
import sympy as sp
from tangent54 import H,xi,Y,line,steps,K,ROWS,S,boxes,flat,prefix
from itertools import product,permutations
from math import lcm
from replaycross import run as reconstruct
from checkcross import controls
from verifycross import parse,evaluate,verify,setup


def inverse_bound(H):
    x=sp.Symbol('x')
    a=sp.Rational(1,3);h=sp.Rational(87,200);t=sp.Rational(27,10)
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
    r=1-sp.Rational(2,m-7)
    z=sp.Symbol('z')
    threshold=sp.Rational(27,10)
    x=z+threshold
    u=x-a
    g=sp.cancel((a+r*u)/(a+(u-a)**2/(1-a)+r*u*u/a))
    for f in (g,-g.diff(z),g.diff(z,2),-(u*g).diff(z)):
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


def quadratic(M):
    # Positive coefficients of det(tI+M) by the trace recurrence.
    I=range(6)
    B=[[int(i==j) for j in I] for i in I]
    for k in range(1,7):
        D=[[sum(M[i][l]*B[l][j] for l in I) for j in I] for i in I]
        a,r=divmod(sum(D[i][i] for i in I),k)
        assert r==0 and a>0
        B=[[(a if i==j else 0)-D[i][j] for j in I] for i in I]


def test_form(x,row,level):
    diag=[Q(a*comb(27-k,level),comb(k,level)) for k,a in zip(K,row)]
    g=[s*(27-k)/18 for k,s in zip(K,x)] if level==1 else [Q(0)]*3
    m=lcm(*(z.denominator for z in diag+g))
    D=[int(v*m) for v in diag]
    h=[int(v*m) for v in g]
    def cost(y):
        total=0
        for i in range(3):
            r,t=y[i],y[i+3]
            z,w=y[i-1 if i else 2],y[(i+2)%3+3]
            l=(i+1)%3
            total+=D[i]*(r*r+t*t)
            total+=m*(row[3+l]*(r*z-t*w)+row[6+l]*(r*w+t*z))
        return total+sum(a*b for a,b in zip(y,h))*sum(a*b for a,b in zip(y,row[9:15]))
    e=[tuple(int(j==i) for j in range(6)) for i in range(6)]
    M=[[cost([x+y for x,y in zip(a,b)])-cost(a)-cost(b) for b in e] for a in e]
    quadratic(M)


def strict(A,B,C,L,U):
    # A t^2 + 2 B t + C < 0
    for s in (L,U):
        assert A*s*s+2*B*s+C<0
    if A<0 and L<-Q(B,A)<U:assert A*C>B*B


def polynomial(limits,row):
    # Interpolate in the three coordinates, then consider the full phase
    # interval by a quadratic vertex test after clearing 1+t^2.
    pts=[(lo,(lo+hi)/2,hi) for lo,hi in limits[:3]]
    m=lcm(*(x.denominator for p in pts for x in p))*5
    pts=[[int(x*m) for x in p] for p in pts]
    def val(x):
        a=sum(row[i]*(m*m-x[i]**2)-row[3+i]*x[i-1]*x[i-2] for i in range(3))
        a+=row[-1]*(sum(s*s for s in x)-2*m*m//5)
        return [a,m*sum(g*z for g,z in zip(x,row[3:6])),m*sum(g*z for g,z in zip(x,row[6:9]))]
    V=[val(x) for x in product(*pts)]
    for r in (1,3,9):
        prev=V.copy()
        for j in range(27):
            if j//r%3==1:V[j]=[4*y-x-z for x,y,z in zip(prev[j-r],prev[j],prev[j+r])]
            else:V[j]=[2*v for v in V[j]]
    for a,b,c in V:
        strict(-c,b,c,*limits[3])
        strict(a-c,b,a+c,*limits[3])


def treecheck(tree):
    # Normalized dyadic intervals, with an explicit stack.
    todo=[[(0,1)]*4]
    n=m=0
    roots=[(Q(0),Q(289,500)),(Q(0),Q(271,500)),(Q(0),Q(64,125)),(Q(-1),Q(1))]
    def endpoints(index):
        return [(u+(v-u)*Q(t,r),u+(v-u)*Q(t+1,r))
                for (u,v),(t,r) in zip(roots,index)]
    for r in tree:
        item=todo.pop()
        if type(r)==int:
            i,j=item[r]
            for b in (1,0):
                z=item.copy()
                z[r]=(2*i+b,2*j)
                todo.append(z)
            continue
        lim=endpoints(item)
        if r is None:
            assert 5*sum(v*v for u,v in lim[:3])<2
            n+=1
        else:
            assert min(r[:3])>0 and r[15]>=0
            for x in product(*lim[:3]):test_form(x,r,1)
            test_form([],r,2)
            polynomial(lim,r)
            m+=1
    assert not todo
    print('leaves, quadratic forms, phase quadratics:',n,m,9*m,54*m)


def active_pairs():
    # Compare all actual primitive strings instead of the two sector envelopes.
    count=0
    for d,(den,nums) in enumerate(ROWS):
        n=27-d
        target=sum(nums[:3])+2*d*nums[3]+Q(2,5)*sum(nums[4:7])+Q(64,125)**2*nums[7]
        assert target*n<3*den*S[d]**2
        for i,k in enumerate(K):
            for w in range(2*d+1):
                b=2*k-w
                for j in range(b//2+1):
                    h=b-2*j
                    if h+j>n:continue
                    a=nums[i]+w*nums[3]
                    if h==0:
                        for v,z in enumerate(nums[4:]):
                            if v==3 and i!=2:continue
                            if w in (0,2*d) or (w==2 and (v==i or v==3)):
                                a+=Q(z*comb(n,j),comb(27,k))
                    assert j*(n-h-j+1)*den<=n*a
                    count+=1
    cap=Q(4868,10000)
    _,g=rational_functions(H,27)
    assert (H-Q(1,3))*g<cap**2
    w=[cap]*22+[S[-1]-22*cap]+[S[i-1]-S[i] for i in (4,3,2,1)]
    assert all(u>=v>0 for u,v in zip(w,w[1:]))
    assert sum(t*t for t in w)==prefix()-Q(1,3)
    print('active strings and last five increments:',count,*w[-5:])


def fails(f,*args):
    try:f(*args)
    except (AssertionError,StopIteration):return
    raise AssertionError('damaged test accepted')


def damage(tree,raw,cert):
    fails(boxes,tree[:-1])
    fails(boxes,[None])
    fails(boxes,tree+[None])
    a=next(i for i,r in enumerate(tree) if isinstance(r,list))
    for j in range(16):
        bad=tree.copy()
        r=tree[a].copy()
        r[j]=-10**20
        bad[a]=r
        fails(boxes,bad)
    for d,(den,r) in enumerate(ROWS):fails(flat,d,den,[r[0]-den,*r[1:]])
    print('tree errors, damaged multipliers and sector errors:',3,16,5)
    rows=parse(K,cert)
    def ev(ks,par,w):evaluate(ks,par,w,tangent=True)
    fails(ev,(5,11,11),raw,rows)
    fails(ev,K,[548,*raw[1:]],rows)
    for key in [('mean',),('tail',435),('res',435)]:
        w=rows.copy();del w[key]
        fails(ev,K,raw,w)
    for key in [('res',455),('tail',403),('P',16,12)]:
        fails(ev,K,raw,{**rows,key:1})
    print('wrong scope, parameters, required rows, centers or order:',8)

    count=0
    for row in cert:
        if row[0] in ('one','f'):continue
        v=row[-1]
        fails(parse,K,[row[:-1]+[[-1]+v[1:] if type(v)==list else -1]])
        count+=1
    cubes=setup(K)[-1]
    for i,j,k in cubes:
        name=('pos',2*K[i-1],2) if i<=3 else ('us',2*K[i-4])
        mat=rows[name]
        mat[j][k]+=1
        if k!=j:mat[k][j]+=1
        assert evaluate(K,raw,rows,cube=(i,j,k),tangent=True)>0
        mat[j][k]-=1
        if k!=j:mat[k][j]-=1
    bad=[r.copy() for r in cert]
    next(r for r in bad if r[0]=='one')[-1]+=10**60
    try:verify(K,raw,bad,tangent=True)
    except AssertionError as exc:assert exc.args and exc.args[0]>0
    else:raise AssertionError('false final bound')
    print('sign or pivot, cubic and final errors:',count,len(cubes),1)


def tangent_sign():
    from integer import wedge,adjoint,norm,mult
    from math import factorial as fac
    # Two whole pairs. Vary their opposite phases, then rotate two
    # orbitals across the pairs by a real or imaginary off-diagonal generator.
    w={3:(1,0),12:(1,0)}
    for z in ({3:(0,1),12:(0,-1)},{6:(-1,0),9:(-1,0)},{6:(0,-1),9:(0,1)}):
        assert norm(z)==2 and not adjoint(w,z)
        assert wedge(z,z)=={15:(2,0)}
        y={i:mult(c,(0,1)) for i,c in z.items()}
        assert wedge(y,y)=={15:(-2,0)}
    # Count lifts on the remaining 25 pairs independently.
    for i,j,k in permutations(K):
        assert Q(comb(25,i-1),comb(27,i))==Q(i*(27-i),27*26)
        def count(a,b,c):return fac(a+b+c)//(fac(a)*fac(b)*fac(c))
        for h in range(1,min(i,j)+1):
            u=Q(count(i-h,j-h,k),count(i,j,k))
            t=u*u*Q(comb(27,i)*comb(27,j),comb(27-2*h,i-h)*comb(27-2*h,j-h))
            assert t==Q(comb(i,h)*comb(j,h),comb(27-i,h)*comb(27-j,h))
    print('real and imaginary tangent signs and all common levels checked')


def run():
    tangent_sign()
    def read(name):return json.loads(Path(__file__).with_name(name+'.json').read_text())
    tree=read('tangent54')
    raw,cert=read('last54')
    assert K==(8,9,10) and H==Q(6115,1000) and xi==Q(27,10)
    treecheck(tree)
    active_pairs()
    compare_lines(K,H)
    inverse_bound(sp.Rational(H))
    assert min(steps())>0
    print('57 linear systems and reciprocal estimate checked')
    controls(K)
    from replaycross import trial
    assert trial(16,18,20)==Q(165308,345)
    assert sorted({comb(2*a+2*b,2*a) for a,b,c in permutations(K)})==[2203961430,7307872110,33578000610]
    print('new and prior lists:',reconstruct(K,raw,cert,tangent=True),
          reconstruct(K,*read('cross54')['8-9-10']))
    damage(tree,raw,cert)


if __name__=='__main__':
    run()
