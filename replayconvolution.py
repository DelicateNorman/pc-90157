"""Compare restricted trace equations to the unscaled binomial identities."""
from flint import fmpq as Q, fmpq_mat as Mat, ctx
from math import comb
ctx.threads = 1


def matrices(r, alpha, v):
    a, beta = 2*r, 1-alpha
    w = [v*j*j*(1+a-j) for j in range(a+1)]
    P, D, C = (Mat(a,a) for _ in range(3))
    for j in range(1, a+1):
        P[j-1,j-1] = D[j-1,j-1] = C[j-1,j-1] = 1
        for h in range(j-1, 0, -1):
            b = w[h+1] if h%2 == 0 else 1
            m = 1 if h%2 == 0 else w[h+1]
            D[j-1,h-1] = D[j-1,h]*m/(j-h)
            C[h-1,j-1] = -C[h,j-1]*beta*b/((j-h)*(1+(j+h+1)*beta*v))
        for t in range(j+1, a+1):
            b = w[t] if t%2 else 1
            P[j-1,t-1] = -P[j-1,t-2]*alpha*b/((t-j)*(1+(j+t+1)*alpha*v))
    return P*D*C

def original(r, k, l):
    a, p = 2*r, l-r
    tau = Q(1,2*k)+Q(1,2*p)
    scale = [Q(1)]
    for j in range(1, a+1):
        scale.append(scale[-1]*((a+1-j) if j%2 else 1/(j*j*tau)))
    def raw(d):
        return Mat([[Q((-1)**(j-h)*comb(j,h)**2,comb(2*d+h+j+1,j-h)) if j>=h else 0
                     for j in range(a+1)] for h in range(a+1)])
    A, B = raw(k), raw(p)
    D = Mat([[(-1)**j*comb(a-j,i-j) if i>=j else 0
              for j in range(a+1)] for i in range(a+1)])
    def restricted(V):
        return Mat([row[1:] for row in V.tolist()[1:]])
    W = restricted(A)*restricted(D)*restricted(B).inv()
    # Deliberate error: mixing the discarded constant via the full inverse.
    wrong = restricted(A*D*B.inv())
    assert W != wrong
    H = matrices(r, Q(p,k+p), tau)
    for i in range(a):
        for j in range(a):
            assert H[i,j] == (-1)**(j+1)*W[i,j]*scale[j+1]/scale[i+1]
    # Set t_* = 1.
    odd = Mat(H.tolist()[::2])
    E = Mat([row[1::2] for row in odd.tolist()])
    x = Mat([[0]*(r-1)+[-1]])*E.inv()
    y = x*Mat([row[::2] for row in odd.tolist()])
    assert min(x.entries()+y.entries()) > 0
    def lift(X):
        return Mat([[0 if i%2==0 else X[0,i//2]*scale[-1]/scale[i]
                     for i in range(a+1)]])
    u, v = lift(x), lift(y)
    f = Q(comb(r+k,r)*comb(r+l,r), comb(r+k+l,r))
    def valid(x0, y0, t):
        return (x0*A+y0*B*D+t*Mat([D.tolist()[-1]])).entries() == [f]+[0]*a
    assert valid(u,v,1)
    assert not valid(u,v,-1)
    for i in range(1, a, 2):
        b = Mat(1, a+1)
        b[0,i] = Q(1,10**40)
        assert not valid(u+b,v,1) and not valid(u,v+b,1)
    return a*a, 2*r+2

def walk(limit):
    # Unit mass initially at site one (sequence index zero).
    for n in range(limit+1):
        target = {}
        q = n//2
        for h in range(-q,q+1):
            v = (-1)**(q-h)*comb(2*q,h+q)
            if n%2:
                target[2*h] = target.get(2*h,0)+v
                target[2*h+2] = target.get(2*h+2,0)-v
            else:
                target[2*h+1] = v
        for alpha in (Q(0),Q(1,3),Q(1,2),Q(1)):
            paths = {}
            for p in range(n+1):
                for s in range(n-p+1):
                    d = n-p-s
                    j = 1+p-d+s
                    m = comb(n,p)*comb(n-p,s)
                    paths[j] = paths.get(j,0)+m*(-alpha)**p*(alpha-1)**s
            assert paths == target
    return (limit+1)*4


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(walk(32), "constant-profile polynomial comparisons")
    results = []
    for r in [1, 2, 3, 4, 5, 7, 10, 15, 21]:
        c = max(j*j*(2*r+1-j) for j in range(1,2*r+1))
        b = c//4+1
        p = (b*c+4*b-c-1)//(4*b-c)
        for k, s in [(b,p),(p,b),(c//2,c//2),(c,2*c)]:
            assert c*(k+s)<=4*k*s
            results.append(original(r,k,s+r))
    print(len(results), "systems;", sum(x for x,y in results), "entries;",
          sum(y for x,y in results), "alterations detected")
