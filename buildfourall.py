"""Reconstruct the integer certificate from the rows and the two normalizations."""
from pathlib import Path
import json
import sympy as s
from verifyfourall import system,cleared,k,m

if not __debug__:
    raise RuntimeError('enable assertions')


def pivot(a,b):
    t=b-a
    return (6*a*(b-2)*(b-1)**2*(t-1)*(t-3)*t**2
            *(2*a+3)*(2*t+1)*(a+1)**3*(a+2)**3)


def nodes(L):
    # Column 16 (zero-based) is omitted here. Check it in the full identity.
    columns=list(zip(*L,strict=True))
    E=s.eye(18)
    for u in range(19):
        for v in range(19-u):
            a=u+2
            b=2*a+2+v
            rows=[[p.eval({k:a,m:b}) for p in column] for column in columns]
            A=s.Matrix(rows[:16]+[list(E[15,:]),list(E[15,:]+2*E[16,:])])
            rhs=s.zeros(18,1)
            rhs[16]=pivot(a,b)
            w=A.inv(method='DM')*rhs
            assert (s.Matrix(rows)*w).is_zero_matrix
            assert all(x.is_Integer for x in w)
            yield (u,v),list(w)


def restore():
    values=dict(nodes(cleared(system())))
    print(len(values),'nonsingular systems')
    def basis(z):
        p=s.Poly(1,k,m,domain='QQ')
        for i in range(19):
            yield p
            p=p*s.Poly(z-i,k,m,domain='QQ')*s.Rational(1,i+1)
    U=list(basis(k-2))
    V=list(basis(m-2*k-2))
    out=[s.Poly(0,k,m,domain='QQ') for _ in range(18)]
    def difference(T,i,j):
        return {(a,b):[x-y for x,y in zip(T[a+i,b+j],w)] for (a,b),w in T.items()
                if (a+i,b+j) in T}
    for p in U:
        z=values
        for q in V:
            if not z:break
            term=p*q
            out=[a+term*c for a,c in zip(out,z[0,0])]
            z=difference(z,0,1)
        values=difference(values,1,0)
    return [[[i,j,int(c)] for (i,j),c in p.set_domain('ZZ').terms()] for p in out]


if __name__=='__main__':
    data=restore()
    path=Path(__file__).with_name('fourall.json')
    if path.exists():
        assert data==json.loads(path.read_text())
        print('matched all',sum(map(len,data)),'monomials')
    else:
        path.write_text(json.dumps(data)+'\n')
