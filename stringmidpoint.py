"""Second check in two-copy string weights. Requires python-flint."""
from math import comb
from flint import fmpq_mat as Matrix, fmpq as Q, ctx

ctx.threads = 1


def dual(r, k, l):
    a = 2*r
    def columns(p):
        return [[comb(h, j)*comb(2*p+h+j, j) for j in range(a+1)]
                for h in range(a+1)]

    T, U = columns(k), columns(l-r)
    # Each row is the vector of coefficients multiplying [f, lambda]
    # in f*T_0 - U_a + lambda.(U - transform(T)), before the -U_a.
    D = Matrix([[(-1)**j*comb(a-j, i-j) if i >= j else 0
                 for j in range(a+1)] for i in range(a+1)])
    A = (-Matrix(T)*D.transpose()).tolist()
    rows = [[1]+v for v in A] + [[0]+v for v in U]
    rhs = [[0] for _ in T] + [[v[-1]] for v in U]
    even = list(range(0, a+1, 2)) + list(range(a+1, 2*a+2, 2))
    sol = Matrix([rows[i] for i in even]).solve(Matrix([rhs[i] for i in even]))
    assert sol[0, 0] == Q(comb(r+l, r)*comb(r+k, r), comb(r+k+l, r))
    delta = Matrix(rows)*sol - Matrix(rhs)
    assert all(delta[i, 0] == 0 for i in even)
    return [delta[i, 0] for i in range(len(rows)) if i not in even]

if __name__ == "__main__":
    n = signs = 0
    for r in [1, 2, 3, 4, 6, 8, 10, 12, 16, 20, 24, 32]:
        c = max(j*j*(2*r+1-j) for j in range(1, 2*r+1))
        u, v = c//2 + 1, c*(c+2)//4
        for k, p in [(u, v), (v, u), (c, c), (c, c+r), (c+r, c)]:
            s = dual(r, k, r+p)
            assert min(s) > 0
            n += 1
            signs += len(s)
    print(n, "string systems;", signs, "positive coefficients")
    assert min(dual(4, 36, 36)) < 0
    print("Outside the claim, (4,36,36) fails the strict sign test.")
