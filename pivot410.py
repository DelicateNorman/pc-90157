"""Eight-particle comparison by exact transfer coordinates; symbolic last interval."""
from fractions import Fraction as R
from math import comb as C, prod


BANDS = [[10,198,341],[11,48,118],[12,39,75],[13,34,57],[14,33,47],[15,32,41],[16,31,36],[17,30,33],[18,29,30],[19,28,29],[20,27,27],[21,26,26],[22,25,25],[23,24,24]]


def system(k,l):
    Q=[]
    for s in range(9):
        T=[sum((-1)**i*C(8-s,i)*C(2*l-s,i)*C(s,h-i)
               for i in range(h+1)) for h in range(9)]
        y=[R(0)]*9
        for i in reversed(range(9)):
            y[i]=R(T[i])-sum(C(h,i)**2*y[h]/C(2*k+2*h,h-i) for h in range(i+1,9))
        Q.append(y)
    m=l+k+4
    return [[R(int(j==i))for i in range(9)]for j in range(9)]+[list(x) for x in zip(*Q)],R(C(2*l+8,8)*C(m,4),C(k+4,4)*C(l+4,4))
def solve(A,b):
    a=[list(row)+[v]for row,v in zip(zip(*A),b)]
    for i in range(9):
        h=next((s for s in range(i,9) if a[s][i]),None)
        assert h is not None
        a[i],a[h]=a[h],a[i]
        a[i]=[v/a[i][i] for v in a[i]]
        for j in range(9):
            if j!=i:a[j]=[v-a[j][i]*u for v,u in zip(a[j],a[i])]
    return [x[-1]for x in a]

def exact():
    count=0
    for k,lo,hi in BANDS:
        for l in range(lo,hi+1):
            A,b=system(k,l)
            ids=[1,3,5,7,10,12,14,16]
            rows=[[-R(1)]*9]+[A[i] for i in ids]
            v=solve(rows,[-b]+[0]*8)
            assert v[0]==1 and min(v)>0
            assert [sum(a*c for a,c in zip(v,col)) for col in zip(*rows)]==[-b]+[0]*8
            if k==10:uniform(l+14)
            count+=1
    assert count==319
    print(count,'positive identities; uniform equality tests at 144 points')


def uniform(m):
    k=10
    l=m-14
    g=lambda a:R(a*(m-a),m-1)
    s=R(6,C(m-k,2))
    t=R(C(l,2),C(m-k,2))
    L=1-R(1,C(2*m,2))
    b=R(4*l,m-k-1)
    S=s*g(k)/g(4)
    T=t*g(k)/g(l)
    assert b+s*g(k)==g(4) and b+t*g(k)==g(l)
    beta=R(k*(m+1-k),(k+4)*(l+1))
    delta=1-beta*b/((1-beta*t)*g(k))
    def mean(q):return R(C(2*q,2),C(2*m,2))
    assert beta*mean(k+4)-mean(k)==(1-beta*t)*g(k)*delta*L
    M=C(2*k,2)/g(k)
    B=(S+T)*delta/(1+delta)
    d=R((k+1)*(m-k),m)
    G=R(k*(m-k),m)
    eta=1-R(21,2*m)
    sigma=1-R(57,10*m)
    y=3*sigma/(2-sigma)
    e=(y-eta)**2
    o=[R(a,m-a) for a in (4,k,l)]
    p=[R(C(a,2),C(m-a,2)) for a in (4,k,l)]
    assert R(1,2)<sigma<1 and 0<eta<min(1,y)
    assert sigma*sigma-sigma+2*prod(o)>0 and sigma**2>p[0]*p[1]
    assert sigma**3>sigma*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    assert 4*eta>e and (4*eta-e)**2>o[0]*o[2]*(4-e)**2
    assert beta*t<1 and M>1 and all(0<a<1 for a in (S,T,delta,B))
    assert (1-B)*G*(1-eta**2)>L*d*(d+G)*B*(M-1)


def bound():
    from math import factorial
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix
    x=sp.symbols("x")
    l=342+x
    k=10
    def b(v,h):return sp.prod(v-i for i in range(h))/sp.Integer(factorial(h))
    def symbolic(k,l):
        Q=[]
        for s in range(9):
            T=[sum((-1)**i*C(8-s,i)*b(2*l-s,i)*C(s,h-i)
                   for i in range(h+1)) for h in range(9)]
            y=[sp.Integer(0)]*9
            for i in reversed(range(9)):
                y[i]=sp.expand(T[i]-sum(C(h,i)**2*y[h]/C(2*k+2*h,h-i) for h in range(i+1,9)))
            Q.append(y)
        m=l+k+4
        return [[int(j==i)for i in range(9)]for j in range(9)]+[list(v) for v in zip(*Q)],sp.cancel(b(2*l+8,8)*b(m,4)/C(k+4,4)/b(l+4,4))
    A,f=symbolic(k,l)
    idx=[1,2,5,7,10,12,14,16]
    mat=sp.Matrix([[-1]*9]+[A[i] for i in idx]).T
    G=DomainMatrix.from_Matrix(mat.row_join(sp.Matrix([-1]+[0]*8)))
    y,d=G[:,:-1].solve_den(G[:,-1:])
    v=[sp.cancel(t*f/d.as_expr()) for t in y.to_Matrix()]
    assert all(sp.cancel(q)==0 for q in mat*sp.Matrix(v)-sp.Matrix([-f]+[0]*8))
    polys=[sp.fraction(t) for t in v]
    assert sp.limit(v[0],x,sp.oo)==sp.Rational(207,199)
    polys.append((207*polys[0][1]-199*polys[0][0],))
    degrees=[]
    for row in polys:
        for val in row:
            p=sp.Poly(val,x)
            assert min(p.all_coeffs())>0
            degrees.append(p.degree())
    print('strict signs',sum(i+1 for i in degrees),'degrees',degrees)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    exact()
    bound()
