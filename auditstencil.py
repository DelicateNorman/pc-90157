"""Independent exact controls and deliberate errors for the stencil certificates."""
from fractions import Fraction as Q
from math import comb, factorial
from itertools import product
from flint import fmpq as F, fmpq_mat as Mat, ctx

ctx.threads = 1


def tail():
    z = Q(7,2)
    # Use the exact even power 12^7 for the first omitted term.
    assert z**2 > 12
    assert Q(12**7,factorial(14))/(1-z/15) < Q(1,1800)
    assert 2/(Q(4,27)-Q(1,4*85**2)-Q(1,8*85**3)) < Q(1351,100)
    for r in range(3,501):
        n = 2*r+1
        d = max(j*j*(n-j) for j in range(1,n))
        if r >= 42:
            assert 200*n**3 <= 1351*d
        for u in (21,22):
            if r < 2*u:
                continue
            groups = {(min(i,u),min(r-i,u)) for i in range(r)}
            assert groups == {(u,j) for j in range(1,u+1)} | {(j,u) for j in range(u)}


def columns(r, k, p):
    # Directly from the forward positive string weights and complementation.
    a = 2*r
    def basis(d):
        return Mat([[comb(h,i)*comb(2*d+h+i,i) for h in range(a+1)]
                    for i in range(a+1)])
    rev = Mat([[(-1)**j*comb(a-j,i-j) if j <= i else 0
                for j in range(a+1)] for i in range(a+1)])
    # The string column h must be divided by C(2d+2h,h) to give unit diagonal.
    def normalize(B, d):
        return Mat([[x/F(comb(2*d+2*j,j)) for j, x in enumerate(row)]
                    for row in B.tolist()])
    A = normalize(basis(k),k)
    B = normalize(basis(p),p)
    def pos(M):
        return Mat([row[1:] for row in M.tolist()[1:]])
    h = pos(A).inv()*pos(rev)*pos(B)
    assert h != pos(A.inv()*rev*B)
    tau = F(1,2*k)+F(1,2*p)
    scale = [F(1)]
    for j in range(1,a+1):
        scale.append(scale[-1]*((a-j+1) if j%2 else 1/(tau*j*j)))
    return [[(-1)**j*h[i-1,j-1]*scale[j]/scale[i]
             for i in range(1,a,2)] for j in range(1,a+1)]


def value(c, x):
    return sum(a*b for a,b in zip(c,x))


def minimum(c,i,face=None):
    g = F(3,2)
    def scan(indices):
        s = 0
        for j in indices:
            s += c[j]
            s = min(g*s,s/g)
        return s
    b = c[i]+scan(range(len(c)-1,i,-1))
    if face is None:
        return b+scan(range(i))
    return face*b+c[i-1]+scan(range(i-1))


def test_columns(r, k, p):
    cols = columns(r,k,p)
    g = F(3,2)
    vertices=[]
    for bits in product((1/g,g),repeat=r-1):
        v=[F(1)]
        for q in bits:v.append(v[-1]*q)
        vertices.append(v)
    count=0
    def try_both(c,i,f=None):
        nonlocal count
        for sign in (1,-1):
            row = [sign*x for x in c]
            exact = min(value(row,v)/v[i-(f is not None)] for v in vertices
                        if f is None or v[i] == f*v[i-1])
            assert minimum(row,i,f) == exact
            assert (exact > 0) == (sign == 1)
        count += 1
    for i in range(r):
        try_both(cols[2*i],i)
        if i:
            # These small examples allow all internal even columns.
            E = Mat(cols[1:-1:2]).transpose()
            eq = E.tolist()
            eq[i] = [u-v for u,v in zip(eq[i],eq[i-1])]
            del eq[i-1]
            rhs = Mat([[int(j==i-1)] for j in range(r-1)])
            c = (E*Mat(eq).solve(rhs)).entries()
            try_both(c,i,g)
            try_both([-x for x in c],i,1/g)
    try_both([-x for x in cols[-1]],r-1)
    return count


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("enable assertions")
    tail()
    total = cases = 0
    for r in (3,4,5,6,7,8):
        c = max(j*j*(2*r+1-j) for j in range(1,2*r+1))
        b = c//4+1
        p = (b*c+4*b-c-1)//(4*b-c)
        for k,h in ((c//2,c//2),(p,b),(b,p),(2*c,c)):
            assert c*(k+h)<=4*k*h
            total += test_columns(r,k,h)
            cases += 1
    print(cases, "full-inverse errors and",total,"reversed signs detected")
